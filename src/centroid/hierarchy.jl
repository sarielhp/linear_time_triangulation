struct Run
    geometry::Geometry
    padded::Int
    reversed::Bool
    blocks::Vector{Union{Block,Nothing}}
    suppliers::Vector{Union{Supplier,Nothing}}
    stats::Statistics
end

function rightmost(g,a,b)
    vertex(g,a)[1] >= vertex(g,b)[1] ? a : b
end

function layout(g::Geometry;reversed=false,strategy=:online,profile=false)
    strategy in (:online,:batch,:centroid) || throw(ArgumentError("expected strategy=:online, :batch or :centroid"))
    n = edge_count(g)
    padded = nextpow(2,n)
    blocks = Vector{Union{Nothing,Block}}(nothing,2padded-1)
    for i in 0:n-1
        blocks[padded+i] = Block(i,i+1,1,rightmost(g,i,i+1))
    end
    for i in padded-1:-1:1
        left = blocks[2i]
        isnothing(left) && continue
        right = blocks[2i+1]
        hi = isnothing(right) ? left.hi : right.hi
        extreme = isnothing(right) ? left.extreme : rightmost(g,left.extreme,right.extreme)
        blocks[i] = Block(left.lo,hi,2left.width,extreme)
    end
    Run(g,padded,reversed,blocks,Vector{Union{Nothing,Supplier}}(nothing,length(blocks)),
        Statistics(;strategy,phases=profile ? PhaseTimes() : nothing))
end

const DEFAULT_BASE_LIMIT = 64
const DEFAULT_FINE_FLOOR = 48
const DEFAULT_SAMPLE_DIVISOR = 1
const DEFAULT_ROOT_STOP = 48

function thresholds(width;fine_floor=DEFAULT_FINE_FLOOR,sample_divisor=DEFAULT_SAMPLE_DIVISOR)
    j = trailing_zeros(width)
    fine = max(fine_floor,1<<(j÷4))
    fine,max(fine,(1<<(7j÷8))÷sample_divisor)
end

function refine(run::Run,b::Block,root::Face,stop,sample_stop;audit=nothing)
    g = run.geometry
    pending = [(root,0)]
    leaves = Face[]
    sample = Gap[]
    walls = Gap[]
    while !isempty(pending)
        run.stats.max_pending_faces = max(run.stats.max_pending_faces,length(pending))
        f,depth = pop!(pending)
        run.stats.max_depth = max(run.stats.max_depth,depth)
        if f.marks <= stop
            push!(leaves,f)
            continue
        end
        gap = find_cut(g,f,b,run.padded,run.suppliers,run.stats;audit)
        push!(walls,gap)
        a,z = split_face(g,f,gap,length(walls))
        f.marks > sample_stop && push!(sample,gap)
        run.stats.cuts += 1
        isnothing(audit) || audit(:cut,(;block=b,face=f,gap,children=(a,z)))
        # Visit children in the same boundary order as the pair returned by split.
        push!(pending,(z,depth+1),(a,depth+1))
    end
    (;leaves,sample,walls)
end

function build!(run::Run;audit=nothing,base_limit=DEFAULT_BASE_LIMIT,
        fine_floor=DEFAULT_FINE_FLOOR,sample_divisor=DEFAULT_SAMPLE_DIVISOR)
    g = run.geometry
    for id in lastindex(run.blocks):-1:2
        b = run.blocks[id]
        isnothing(b) && continue
        if b.hi-b.lo <= base_limit
            run.suppliers[id] = Supplier(b,Gap[],nothing)
        else
            root = open_root(g,b.lo,b.hi,b.extreme)
            fine,coarse = thresholds(b.width;fine_floor,sample_divisor)
            result = refine(run,b,root,fine,coarse;audit)
            map = @phase run.stats maps query_map(g,b,result.leaves,length(result.walls),run.stats)
            run.suppliers[id] = Supplier(b,result.sample,map)
            run.stats.stored_probe_segments += length(map.probe)
            run.stats.stored_compact_entries += sum(f->length(f.entries),map.cells)
            run.stats.stored_sample_walls += length(result.sample)
        end
        run.stats.blocks += 1
    end
    run
end

"""Query a completed non-root block by heap index. The input and result use
physical coordinates. Contact carriers and parameters use the original
array order, including for clockwise polygon input.
"""
function query(run::Run,id::Int,origin,d::Int)
    d in (-1,1) || throw(ArgumentError("direction must be -1 or 1"))
    p = point(origin)
    lower,_,upper,_ = run.geometry.frame
    lower[1] <= p[1] <= upper[1] && lower[2] <= p[2] <= upper[2] ||
        throw(ArgumentError("ray origin must lie in the enclosing frame"))
    supplier = run.suppliers[id]
    isnothing(supplier) && throw(ArgumentError("block has no completed query map"))
    hit = physical_query(run.geometry,supplier,p,d,run.stats)
    run.reversed && on_chain(hit) || return hit
    edge = edge_count(run.geometry) - hit.carrier
    carrier = iszero(edge) ? edge_count(run.geometry) : edge
    Contact(hit.point,carrier,carrier-(hit.parameter-(hit.carrier-1)))
end
