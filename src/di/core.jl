# The compact boundary and incidence primitives come from the shared implementation.
struct Chord
    gap::S.Gap
    generator::Int                  # One-based original vertex index, even when unanchored.
end

struct Subdivision
    cells::Vector{S.Face}
    chords::Vector{Chord}           # Cell wall IDs index this vector.
end

struct RoughMap
    subdivision::Subdivision
    separator::Vector{Int}
    group_of::Vector{Int}            # Zero denotes a separator cell.
    groups::Vector{Vector{Int}}
    separator_targets::Vector{Int}
    group_targets::Vector{Vector{Int}}
end

Base.@kwdef mutable struct Statistics
    small_guides::Int = 0
    rough_blocks::Int = 0
    graph_cells::Int = 0
    graph_arcs::Int = 0
    separator_cells::Int = 0
    max_group_cells::Int = 0
    small_guide_edge_tests::Int = 0
    shoot_calls::Int = 0
    recursive_shoots::Int = 0
    memoized_shoots::Int = 0
    small_shoots::Int = 0
    small_shoot_edge_tests::Int = 0
    routed_shoots::Int = 0
    routing_entries::Int = 0
    separator_target_queries::Int = 0
    group_target_queries::Int = 0
    group_routes::Int = 0
    max_query_depth::Int = 0
    generator_hits::Int = 0
    weight_splits::Int = 0
    chord_splits::Int = 0
    unanchored_splits::Int = 0
    searches::Int = 0
    rounds::Int = 0
    multiround_searches::Int = 0
    max_rounds::Int = 0
    guide_endpoints::Int = 0
    tested_chords::Int = 0
    unanchored_trials::Int = 0
    surviving_light_arcs::Int = 0
    max_round_wall_count::Int = 0
    max_round_bank_edges::Int = 0
end

mutable struct Hierarchy
    geometry::S.Geometry
    K::Int
    padded::Int
    blocks::Vector{Union{Nothing,S.Block}}
    maps::Vector{Union{Nothing,RoughMap}}
    small_guides::Vector{Union{Nothing,Vector{Chord}}}
    prefixes::NTuple{2,Vector{Int}}  # Negative and positive banks; index t+2 includes vertex t.
    query_stamp::Vector{Int}
    query_hits::Vector{S.Contact}
    epoch::Int
    stats::Statistics
end

function bank_prefixes(g)
    n = length(g.vertices)
    forward,backward = zeros(Int,n+1),zeros(Int,n+1)
    for t in 1:n-2
        p = S.vertex(g,t)
        next = S.difference(S.vertex(g,t+1),p)
        prev = S.difference(S.vertex(g,t-1),p)
        forward[t+2] = forward[t+1] +
            sum(d -> S.open_sector_contains(next,prev,(0,d)),(-1,1))
        backward[t+2] = backward[t+1] + 2 - (forward[t+2]-forward[t+1])
    end
    forward[end] = forward[end-1]
    backward[end] = backward[end-1]
    backward,forward
end

function layout(g,K)
    n = S.edge_count(g)
    padded = nextpow(2,n)
    blocks = Vector{Union{Nothing,S.Block}}(nothing,2padded-1)
    for i in 0:n-1
        blocks[padded+i] = S.Block(i,i+1,1,S.rightmost(g,i,i+1))
    end
    for i in padded-1:-1:1
        left = blocks[2i]
        isnothing(left) && continue
        right = blocks[2i+1]
        hi,extreme = isnothing(right) ? (left.hi,left.extreme) :
            (right.hi,S.rightmost(g,left.extreme,right.extreme))
        blocks[i] = S.Block(left.lo,hi,2left.width,extreme)
    end
    Hierarchy(g,K,padded,blocks,Vector{Union{Nothing,RoughMap}}(nothing,length(blocks)),
        Vector{Union{Nothing,Vector{Chord}}}(nothing,length(blocks)),bank_prefixes(g),
        zeros(Int,length(blocks)),Vector{S.Contact}(undef,length(blocks)),0,Statistics())
end

is_small(h,b) = (b.hi-b.lo)÷8 < h.K

function bank_weight(h,e)
    lo,hi = minmax(e.a.parameter,e.b.parameter)
    a,b = floor(Int,lo)+1,ceil(Int,hi)-1
    a > b && return 0
    prefix = h.prefixes[e.id == 1 ? 2 : 1]
    prefix[b+2]-prefix[a+1]
end

function cell_weight(h,f)
    weight = 0
    entries = f.entries
    for (i,e) in pairs(entries)
        e.kind == S.BANK && (weight += bank_weight(h,e))
        prev = entries[mod1(i-1,length(entries))]
        S.is_vertex(e.a) || S.is_vertex(prev.b) || continue
        weight += sum(d -> S.enters(h.geometry,e,prev,e.a,prev.b,d),(-1,1))
    end
    weight
end

function block_cover(h,b,e)
    lo,hi = minmax(e.a.parameter,e.b.parameter)
    first_edge,last_edge = floor(Int,lo),ceil(Int,hi)-1
    width = min(nextpow(2,last_edge-first_edge+1),b.width÷2)
    first = S.block_id(h.padded,first_edge,width)
    last = S.block_id(h.padded,last_edge,width)
    first:last
end

function cell_targets(h,b,cells,indices)
    targets = Int[]
    for i in indices, e in cells[i].entries
        e.kind == S.BANK && append!(targets,block_cover(h,b,e))
    end
    unique!(targets)
end

function make_rough_map(h,b,subdivision)
    cells = subdivision.cells
    graph = S.cell_graph(cells,length(subdivision.chords))
    n = length(cells)
    limit = S.partition_limit(n)
    divrem(widen(n)^2,widen(limit)^2) == (limit,0) || (limit -= 1)
    partition = S.PlanarPartitions.separator_partition(graph,limit)
    components,_ = S.connected_groups(graph,partition.part_of)
    group_of = zeros(Int,n)
    groups = Vector{Int}[]
    for group in components
        iszero(partition.part_of[first(group)]) && continue
        push!(groups,group)
        group_of[group] .= length(groups)
    end
    stats = h.stats
    stats.rough_blocks += 1
    stats.graph_cells += n
    stats.graph_arcs += S.BPG.Graphs.ne(graph)
    stats.separator_cells += length(partition.separator)
    stats.max_group_cells = max(stats.max_group_cells,maximum(length,groups;init=0))
    separator_targets = cell_targets(h,b,cells,partition.separator)
    group_targets = [cell_targets(h,b,cells,group) for group in groups]
    RoughMap(subdivision,partition.separator,group_of,groups,separator_targets,group_targets)
end

include("shoot.jl")
include("refine.jl")

function extract_hits(g,root)
    n = length(g.vertices)
    hits = Matrix{S.Contact}(undef,n,2)
    seen = falses(n,2)
    for chord in root.chords
        p = g.vertices[chord.generator]
        a,b = chord.gap.a,chord.gap.b
        if b.point == p
            a,b = b,a
        end
        a.point == p || continue
        col = b.point[2] < p[2] ? 1 : 2
        seen[chord.generator,col] && error("duplicate anchored chord in DI subdivision")
        hits[chord.generator,col] = b
        seen[chord.generator,col] = true
    end
    all(seen) || error("DI subdivision is missing an anchored chord")
    hits
end

function compute_hits(g::S.Geometry,K::Integer;audit=nothing)
    K >= 1 || throw(ArgumentError("K must be positive"))
    h = layout(g,Int(min(K,typemax(Int))))
    for id in lastindex(h.blocks):-1:2
        b = h.blocks[id]
        isnothing(b) && continue
        is_small(h,b) && continue      # Full small guides are materialized on first use.
        subdivision = refine(h,id,(b.hi-b.lo)÷K;audit)
        h.maps[id] = make_rough_map(h,b,subdivision)
    end
    b = h.blocks[1]::S.Block
    root = is_small(h,b) ? small_subdivision(h,1) : refine(h,1,0;audit)
    (;hits=extract_hits(g,root),stats=h.stats,hierarchy=h,root)
end
