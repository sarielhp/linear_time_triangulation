# Walk each side of the slit and each box side with the completed subdivision
# on the left. Crossing the twin skips a cut and continues on the same bank.
function ordered_contacts(g,root,hits)
    (;darts,successors,opposite) = S.boundary_darts(root.cells,length(root.chords))
    n = length(g.vertices)
    banks = ntuple(_ -> [Int[] for _ in 1:n-1],2)
    frame = ntuple(_ -> Int[],4)
    bank_start = findfirst(e -> e.kind == S.BANK && e.id == 1 && e.a.parameter == 0,darts)
    frame_start = findfirst(e -> e.kind == S.FRAME && e.id == 1 && e.a.point == g.frame[1],darts)
    seen = falses(length(hits))
    for start in (bank_start,frame_start)
        isnothing(start) && error("DI output is missing a perimeter cycle")
        cursor = start
        while true
            entry = darts[cursor]
            i = successors[cursor]
            while darts[i].kind == S.WALL
                wall = darts[i]
                if S.is_vertex(wall.b)
                    source = Int(wall.b.parameter)+1
                    column = wall.a.point[2] > wall.b.point[2] ? 2 : 1
                    slot = source+(column-1)*n
                    target = hits[slot]
                    (!seen[slot] && target.point == wall.a.point) ||
                        error("DI wall disagrees with anchored contact")
                    seen[slot] = true
                    if entry.kind == S.BANK
                        push!(banks[S.hit_column(entry.id)][target.carrier],slot)
                    else
                        push!(frame[-target.carrier],slot)
                    end
                end
                i = successors[opposite[i]]
            end
            cursor = i
            cursor == start && break
        end
    end
    all(seen) || error("DI perimeter missed an anchored contact")
    (;hits,banks,frame)
end

function chain_faces(g,contacts)
    (;points,darts,outgoing) = S.chain_darts(g,contacts)
    (;points,faces=S.ordered_faces(points,darts,outgoing))
end

function paper_parameter(K)
    K isa Integer && K >= 16 && ispow2(K) ||
        throw(ArgumentError("K must be a power of two of at least 16"))
    K
end

"""Decompose the interior of a strictly enclosing frame around an open chain.
The two columns of hits give downward and upward contacts in the input indexing.
K controls the rough-map size and the direct case of fewer than 8K edges."""
function decompose_chain(input;frame,K=16)
    vertices = S.point.(collect(input))
    length(vertices) >= 2 || throw(ArgumentError("expected at least two chain vertices"))
    box = S.rectangle(frame...)
    lo,_,hi,_ = box
    all(p -> lo[1]<p[1]<hi[1] && lo[2]<p[2]<hi[2],vertices) ||
        throw(ArgumentError("the frame must strictly enclose the chain"))
    S.check_edges(vertices)
    g = S.Geometry(vertices,box,false)
    run = compute_hits(g,paper_parameter(K))
    contacts = ordered_contacts(g,run.root,run.hits)
    subdivision = chain_faces(g,contacts)
    (;vertices,frame=box,hits=run.hits,subdivision...,stats=run.stats)
end

# The deleted closing edge cuts a sequence of convex open-chain trapezoids.
# Link the crossed walls in edge order as we scan each face. Each crossed
# wall occurs on two faces and one such face leads from it toward vertex 1.
function closing_report(g,hits,faces,points)
    n = length(g.vertices)
    a,b = g.vertices[n],g.vertices[1]
    increasing = a[1] < b[1]
    crossed = zeros(Int,n)
    for (i,p) in pairs(g.vertices)
        if min(a[1],b[1]) < p[1] < max(a[1],b[1])
            y = a[2]+(b[2]-a[2])*(p[1]-a[1])/(b[1]-a[1])
            d = sign(y-p[2])
            col = S.hit_column(d)
            if d*(hits[i,col].point[2]-y) > 0
                crossed[i] = col
            end
        end
    end
    links = zeros(Int,n)
    head = 0
    for face in faces
        first = last = 0
        for e in face
            e.carrier == 0 || continue
            col = crossed[e.source]
            col == 0 && continue
            q = points[e.from == e.source ? e.to : e.from]
            q == hits[e.source,col].point || continue
            last == 0 || error("closing edge crosses three sides of an open trapezoid")
            if first == 0
                first = e.source
            elseif (g.vertices[e.source][1] < g.vertices[first][1]) == increasing
                first,last = e.source,first
            else
                last = e.source
            end
        end
        if last != 0
            links[first] = last
        elseif first != 0 && any(e->e.from == n,face)
            head = first
        end
    end
    report = Int[]
    while head != 0
        push!(report,head)
        head = links[head]
    end
    length(report) == count(!iszero,crossed) || error("incomplete closing-edge walk")
    (;report,crossed)
end

function inward(g,i,col)
    n = length(g.vertices)
    p = g.vertices[i]
    next = S.difference(g.vertices[mod1(i+1,n)],p)
    prev = S.difference(g.vertices[mod1(i-1,n)],p)
    S.open_sector_contains(next,prev,(0,col == 2 ? 1 : -1))
end

"""Triangulate a simple polygon in either orientation using DI's open-chain
refinement. Input vertex abscissas must be distinct. Triangles are CCW and
all output indices refer to the original input."""
function triangulate(input;K=16)
    vertices = S.point.(collect(input))
    n = length(vertices)
    n >= 3 || throw(ArgumentError("expected at least three polygon vertices"))
    area = sum(i -> begin
        a,b = vertices[i],vertices[mod1(i+1,n)]
        a[1]*b[2]-a[2]*b[1]
    end,1:n)
    iszero(area) && throw(ArgumentError("zero polygon area"))
    order = area > 0 ? collect(1:n) : collect(n:-1:1)
    g = S.Geometry(vertices[order],S.enclosing_frame(vertices),false)
    S.check_edges(g.vertices)
    first(g.vertices)[1] != last(g.vertices)[1] || throw(ArgumentError("vertical closing edge"))
    run = compute_hits(g,paper_parameter(K))
    data = ordered_contacts(g,run.root,run.hits)
    results = close_polygon(g,data,order)
    (;vertices,results...,stats=run.stats)
end

function close_polygon(g,data,order)
    n = length(order)
    (;points,faces) = chain_faces(g,data)
    closing = closing_report(g,data.hits,faces,points)
    reports = [Int[] for _ in 1:n]
    for j in 1:n-1
        for slot in data.banks[2][j]
            i,col = mod1(slot,n),cld(slot,n)
            closing.crossed[i] != col && inward(g,i,col) && push!(reports[j],i)
        end
    end
    for i in closing.report
        col = closing.crossed[i]
        inward(g,i,col) && push!(reports[n],i)
    end
    S.MonotoneTriangulation.triangulate_reports(g.vertices,reports,order)
end
