function complete!(run::Run,root;audit=nothing)
    g = run.geometry
    pending = copy(root.leaves)
    faces = Face[]
    while !isempty(pending)
        run.stats.max_pending_faces = max(run.stats.max_pending_faces,length(pending))
        f = pop!(pending)
        segments = expand(g,f)
        rays = inward_rays(segments)
        if isempty(rays)
            push!(faces,f)
            continue
        end
        p,d = first(rays)
        best = direct_hit(g,segments,p.point,d)
        isnothing(best) && error("an inward completion ray has no hit")
        gap = Gap(p,best)
        push!(root.walls,gap)
        append!(pending,split_face(g,f,gap,length(root.walls)))
        run.stats.completion_cuts += 1
        isnothing(audit) || audit(:completion,(;gap))
    end
    faces
end

function boundary_darts(faces,wall_count)
    darts = Entry[]
    successors = Int[]
    twins = zeros(Int,wall_count)
    opposite = Int[]
    for f in faces
        start = length(darts)+1
        for e in f.entries
            push!(darts,e)
            j = length(darts)
            push!(successors,j+1)
            push!(opposite,0)
            e.kind == WALL || continue
            first_side = twins[e.id]
            if iszero(first_side)
                twins[e.id] = j
            else
                opposite[j] = first_side
                opposite[first_side] = j
            end
        end
        successors[end] = start
    end
    (;darts,successors,opposite)
end

function walk_perimeter(emit,g::Geometry,faces,count)
    (;darts,successors,opposite) = boundary_darts(faces,count)
    start = findfirst(darts) do e
        g.closed ? e.kind == BANK && e.a.parameter == 0 :
            e.kind == FRAME && e.id == 1 && e.a.point == g.frame[1]
    end
    isnothing(start) && error("original perimeter has no starting dart")
    cursor = start
    while true
        carrier = darts[cursor]
        i = successors[cursor]
        while darts[i].kind == WALL
            wall = darts[i]
            if is_vertex(wall.b)
                emit(carrier,wall.a,wall.b)
            end
            i = successors[opposite[i]]
        end
        cursor = i
        cursor == start && break
    end
end

function original_vertex(g::Geometry,p::Contact)
    id = Int(p.parameter)+1
    g.closed ? mod1(id,edge_count(g)) : id
end

function polygon_output(g,faces,walls,order)
    n = edge_count(g)
    contacts = [Int[] for _ in 1:n]
    walk_perimeter(g,faces,length(walls)) do e,target,source
        push!(contacts[target.carrier],original_vertex(g,source))
    end
    MonotoneTriangulation.triangulate_reports(g.vertices,contacts,order)
end

# Each directed side of a reconstructed physical edge refers to the same
# original carrier or the same source slot of a vertical wall.
struct FaceDart
    from::Int
    to::Int
    carrier::Int
    source::Int
end

hit_column(d) = d > 0 ? 2 : 1

struct ChainOutput
    hits::Matrix{Union{Nothing,Contact}}
    banks::NTuple{2,Vector{Vector{Int}}}
    frame::NTuple{4,Vector{Int}}
end

function chain_contacts(g,root,faces,walls)
    n = length(g.vertices)
    data = ChainOutput(Matrix{Union{Nothing,Contact}}(nothing,n,2),
        ntuple(_->[Int[] for _ in 1:n-1],2),ntuple(_->Int[],4))
    walk_perimeter(g,faces,length(walls)) do e,target,source
        d = target.point[2] > source.point[2] ? 1 : -1
        i = original_vertex(g,source)
        col = hit_column(d)
        isnothing(data.hits[i,col]) || error("two anchored walls occupy one hit slot")
        data.hits[i,col] = target
        slot = i + (col-1)*n
        if e.kind == BANK
            push!(data.banks[hit_column(e.id)][target.carrier],slot)
        else
            push!(data.frame[-target.carrier],slot)
        end
    end
    i = root.extreme+1
    p = vertex(g,root.extreme)
    data.hits[i,1] = frame_exit(g,p,-1)
    data.hits[i,2] = frame_exit(g,p,1)
    all(!isnothing,data.hits) || error("an original vertex is missing a vertical hit")
    push!(data.frame[1],i)
    pushfirst!(data.frame[3],i+n)
    data
end

function merge_banks(forward,reverse,hits)
    out = Int[]
    i,j = 1,length(reverse)
    while i <= length(forward) && j >= 1
        if hits[forward[i]].parameter < hits[reverse[j]].parameter
            push!(out,forward[i])
            i += 1
        else
            push!(out,reverse[j])
            j -= 1
        end
    end
    append!(out,view(forward,i:length(forward)))
    append!(out,view(reverse,j:-1:1))
    out
end

function add_darts!(darts,outgoing,a,b,carrier,source=0)
    i = length(darts)+1
    push!(darts,FaceDart(a,b,carrier,source),FaceDart(b,a,carrier,source))
    push!(outgoing[a],i)
    push!(outgoing[b],i+1)
end

function subdivide!(darts,outgoing,a,b,carrier,slots,node)
    for slot in slots
        z = node[slot]
        add_darts!(darts,outgoing,a,z,carrier)
        a = z
    end
    add_darts!(darts,outgoing,a,b,carrier)
end

function chain_darts(g,data)
    n = length(g.vertices)
    points = [g.vertices;collect(g.frame)]
    node = zeros(Int,length(data.hits))
    for (slot,contact) in pairs(vec(data.hits))
        isnothing(contact) && continue
        push!(points,contact.point)
        node[slot] = length(points)
    end
    outgoing = [Int[] for _ in points]
    darts = FaceDart[]
    for j in 1:n-1
        slots = merge_banks(data.banks[2][j],data.banks[1][j],data.hits)
        subdivide!(darts,outgoing,j,j+1,j,slots,node)
    end
    for i in 1:4
        subdivide!(darts,outgoing,n+i,n+mod1(i+1,4),-i,data.frame[i],node)
    end
    for (s,i) in pairs(node)
        iszero(i) && continue
        source = mod1(s,n)
        add_darts!(darts,outgoing,source,i,0,source)
    end
    (;points,darts,outgoing)
end

twin(i) = xor(i-1,1)+1

function ordered_faces(points,darts,outgoing)
    successor = zeros(Int,length(darts))
    for (i,rotation) in pairs(outgoing)
        sort!(rotation;by=j->difference(points[darts[j].to],points[i]),lt=angle_less,alg=MergeSort)
        for (j,k) in pairs(rotation)
            successor[twin(k)] = rotation[mod1(j-1,length(rotation))]
        end
    end
    faces = Vector{FaceDart}[]
    seen = falses(length(darts))
    for start in eachindex(darts)
        seen[start] && continue
        face = FaceDart[]
        area = Scalar(0)
        cursor = start
        while !seen[cursor]
            seen[cursor] = true
            e = darts[cursor]
            push!(face,e)
            a,b = points[e.from],points[e.to]
            area += a[1]*b[2]-a[2]*b[1]
            cursor = successor[cursor]
        end
        area > 0 && push!(faces,face)
    end
    faces
end

function chain_output(g,b,faces,walls)
    data = chain_contacts(g,b,faces,walls)
    (;points,darts,outgoing) = chain_darts(g,data)
    (;hits=data.hits,points,faces=ordered_faces(points,darts,outgoing))
end
