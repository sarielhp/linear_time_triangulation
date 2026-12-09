function rectangle(xmin,ymin,xmax,ymax)
    xmin < xmax && ymin < ymax || throw(ArgumentError("expected a positive rectangle"))
    (point((xmin,ymin)),point((xmax,ymin)),point((xmax,ymax)),point((xmin,ymax)))
end

function enclosing_frame(vertices)
    minx,maxx = extrema(first,vertices)
    miny,maxy = extrema(last,vertices)
    rectangle(minx-1,miny-1,maxx+1,maxy+1)
end

function check_edges(vertices)
    all(i->vertices[i][1]!=vertices[i+1][1],1:length(vertices)-1) ||
        throw(ArgumentError("input edges must be nonvertical"))
end

function run_root(g::Geometry;audit=nothing,reversed=false,strategy=:online,profile=false,
        base_limit=DEFAULT_BASE_LIMIT,fine_floor=DEFAULT_FINE_FLOOR,
        sample_divisor=DEFAULT_SAMPLE_DIVISOR,root_stop=DEFAULT_ROOT_STOP)
    run = build!(layout(g;reversed,strategy,profile);audit,base_limit,fine_floor,sample_divisor)
    b = run.blocks[1]::Block
    initial = g.closed ? polygon_root(g) : open_root(g,b.lo,b.hi,b.extreme)
    root = refine(run,b,initial,root_stop,typemax(Int);audit)
    faces = @phase run.stats completion complete!(run,root;audit)
    (;run,b,root,faces)
end

"""
    triangulate(vertices; strategy=:online, profile=false, audit=nothing)

Triangulate a simple polygon of either orientation, with distinct vertex
abscissas and no three collinear vertices. The result has exact `vertices`,
CCW `triangles`, `diagonals`, and monotone `pieces`, indexed by the caller's
original vertex IDs, together with the run, root, and operation counters.
Choose :online for manuscript 124, :batch for 125, or :centroid for 142. Pass profile=true
to collect phase durations (nanoseconds) in stats.phases.
"""
function triangulate(input;audit=nothing,strategy=:online,profile=false,
        base_limit=DEFAULT_BASE_LIMIT,fine_floor=DEFAULT_FINE_FLOOR,
        sample_divisor=DEFAULT_SAMPLE_DIVISOR,root_stop=DEFAULT_ROOT_STOP)
    original = Point[point(p) for p in input]
    n = length(original)
    n >= 3 || throw(ArgumentError("at least three polygon vertices are required"))
    area = sum(eachindex(original)) do i
        a,b = original[i],original[mod1(i+1,n)]
        a[1]*b[2]-a[2]*b[1]
    end
    iszero(area) && throw(ArgumentError("polygon has zero signed area"))
    order = area > 0 ? collect(1:n) : collect(n:-1:1)
    vertices = original[order]
    push!(vertices,vertices[1])
    check_edges(vertices)
    g = Geometry(vertices,enclosing_frame(original),true)
    (;run,root,faces) = run_root(g;audit,strategy,profile,reversed=area<0,
        base_limit,fine_floor,sample_divisor,root_stop)
    result = @phase run.stats output polygon_output(g,faces,root.walls,order)
    (;vertices=original,result...,run,root,stats=run.stats)
end

"""
    decompose_chain(vertices; frame, strategy=:online, profile=false, audit=nothing)

Vertically decompose a strictly enclosing rectangle around a simple open
chain, given `frame=(xmin,ymin,xmax,ymax)`. The chain has at least two vertices
with distinct abscissas and no three collinear vertices. `hits[i,1]` goes down
and `hits[i,2]` goes up from original vertex `i`. Each contact carries its
exact point and its original chain edge (positive) or rectangle side
(negative, with sides bottom, right, top, left). The returned `faces` are
interior CCW walks of directed edges indexing `points`, with original
vertices first. A dart with carrier zero is vertical and gives its
generating vertex in `source`. The strategy and profile keywords work as in
`triangulate`.
"""
function decompose_chain(input;frame,audit=nothing,strategy=:online,profile=false,
        base_limit=DEFAULT_BASE_LIMIT,fine_floor=DEFAULT_FINE_FLOOR,
        sample_divisor=DEFAULT_SAMPLE_DIVISOR,root_stop=DEFAULT_ROOT_STOP)
    vertices = Point[point(p) for p in input]
    length(vertices) >= 2 || throw(ArgumentError("at least two chain vertices are required"))
    box = rectangle(frame...)
    a,_,c,_ = box
    all(p->a[1]<p[1]<c[1] && a[2]<p[2]<c[2],vertices) ||
        throw(ArgumentError("frame must strictly enclose the chain"))
    check_edges(vertices)
    g = Geometry(vertices,box,false)
    (;run,b,root,faces) = run_root(g;audit,strategy,profile,
        base_limit,fine_floor,sample_divisor,root_stop)
    result = @phase run.stats output chain_output(g,b,faces,root.walls)
    (;result...,vertices,frame=box,run,root,stats=run.stats)
end
