using .ExactGeometry: Scalar, angle_less, on_segment
using .LocalIncidence: open_sector_contains

const Point = NTuple{2,Scalar}
point(p) = (Scalar(p[1]), Scalar(p[2]))
difference(a,b) = (a[1]-b[1], a[2]-b[2])

struct Geometry
    vertices::Vector{Point}   # A closed array repeats its first physical vertex.
    frame::NTuple{4,Point}    # Lower left, lower right, upper right, upper left.
    closed::Bool
end

edge_count(g::Geometry) = length(g.vertices)-1
vertex(g::Geometry,t::Int) = g.vertices[t+1]

struct Contact
    point::Point
    carrier::Int  # Positive original edge, or negative frame side.
    parameter::Scalar
end

on_chain(p::Contact) = p.carrier > 0
is_vertex(p::Contact) = on_chain(p) && isinteger(p.parameter)

function chain_contact(g::Geometry,t::Scalar,edge=clamp(floor(Int,t)+1,1,edge_count(g)))
    a,b = g.vertices[edge],g.vertices[edge+1]
    p = ExactGeometry.affine_interpolate(a,b,t-(edge-1))
    Contact(p,edge,t)
end
chain_contact(g::Geometry,t::Int,rest...) = chain_contact(g,Scalar(t),rest...)

frame_contact(p,side) = Contact(p,-side,Scalar(0))

# See the incident edge, rather than the chord of a compact bank interval.
function chain_at_x(g::Geometry,edge,x)
    a,b = g.vertices[edge],g.vertices[edge+1]
    fraction = (x-a[1])/(b[1]-a[1])
    Contact((x,a[2]+fraction*(b[2]-a[2])),edge,(edge-1)+fraction)
end

@enum EntryKind BANK FRAME WALL

struct Entry
    kind::EntryKind
    id::Int
    a::Contact
    b::Contact
end

bank(g,a,b) = Entry(BANK,sign(b-a),chain_contact(g,a),chain_contact(g,b))
reverse_entry(e::Entry) = Entry(e.kind,e.kind == BANK ? -e.id : e.id,e.b,e.a)
edge_mass(e::Entry) = e.kind == BANK ? abs(ceil(Int,e.b.parameter)-ceil(Int,e.a.parameter)) : 0
wall_mass(e::Entry) = Int(e.kind == WALL)
edge_span(e::Entry) = floor(Int,min(e.a.parameter,e.b.parameter))+1:ceil(Int,max(e.a.parameter,e.b.parameter))

struct Face
    entries::Vector{Entry}
    marks::Int
    sides::Int
end
Face(entries::Vector{Entry}) = Face(entries,sum(edge_mass,entries;init=0),sum(wall_mass,entries;init=0))

struct Visit
    slot::Int    # A junction is indexed by its outgoing entry.
    contact::Contact
    interior::Bool
end

struct Gap
    a::Contact
    b::Contact
end
direction(gap::Gap) = gap.b.point[2] > gap.a.point[2] ? 1 : -1

function toward(g::Geometry,e::Entry,p::Contact,forward::Bool)
    target = forward ? e.b : e.a
    e.kind != BANK && return difference(target.point,p.point)
    t = p.parameter
    i = target.parameter > t ? floor(Int,t)+1 : ceil(Int,t)-1
    difference(vertex(g,i),p.point)
end

function enters(g::Geometry,outgoing::Entry,incoming::Entry,
        start::Contact,finish::Contact,d::Int)
    u = toward(g,outgoing,start,true)
    v = toward(g,incoming,finish,false)
    open_sector_contains(u,v,(0,d))
end

function same_contact(g::Geometry,a::Contact,b::Contact)
    a.point == b.point || return false
    on_chain(a) && on_chain(b) || return true
    a.parameter == b.parameter || (g.closed && abs(a.parameter-b.parameter) == edge_count(g))
end

function interior_contact(e::Entry,p::Contact)
    if e.kind == BANK
        return on_chain(p) && min(e.a.parameter,e.b.parameter) < p.parameter < max(e.a.parameter,e.b.parameter)
    end
    # Gaps cannot enter or leave through a vertical wall's interior.
    e.kind == FRAME && e.id == -p.carrier && p.point != e.a.point && p.point != e.b.point &&
        on_segment(p.point,e.a.point,e.b.point)
end

"""Return the occurrence entered by a vertical direction, if present."""
function locate(g::Geometry,f::Face,p::Contact,d::Int)
    entries = f.entries
    for (i,e) in pairs(entries)
        previous = entries[mod1(i-1,length(entries))]
        if (same_contact(g,e.a,p) || same_contact(g,previous.b,p)) &&
                enters(g,e,previous,e.a,previous.b,d)
            return Visit(i,e.a,false)
        end
        if interior_contact(e,p) && enters(g,e,e,p,p,d)
            return Visit(i,p,true)
        end
    end
    nothing
end

function split_entries(f::Face,a::Visit,b::Visit)
    result = Entry[]
    slots = zeros(Int,2)
    for (i,e) in pairs(f.entries)
        start = e.a
        visits = a.slot == i ? (b.slot == i ? (1,2) : (1,)) : (b.slot == i ? (2,) : ())
        if length(visits) == 2
            goes_first = !b.interior || (a.interior &&
                (e.kind == BANK ? e.id*(b.contact.parameter-a.contact.parameter) < 0 :
                sum(abs,difference(b.contact.point,e.a.point)) < sum(abs,difference(a.contact.point,e.a.point))))
            goes_first && (visits = (2,1))
        end
        for j in visits
            visit = j == 1 ? a : b
            if visit.interior
                push!(result,Entry(e.kind,e.id,start,visit.contact))
                start = visit.contact
            end
            slots[j] = length(result)+1
        end
        push!(result,Entry(e.kind,e.id,start,e.b))
    end
    result,slots
end

function close_arc(entries,from,to,wall)
    output = Entry[]
    i = from
    while i != to
        push!(output,entries[i])
        i = mod1(i+1,length(entries))
    end
    push!(output,wall)
    Face(output)
end

"""Split at two visits. The first child owns the forward wall dart."""
function split_face(f::Face,gap::Gap,a::Visit,b::Visit,id::Int)
    entries,(i,j) = split_entries(f,a,b)
    i != j || error("gap endpoints refer to the same occurrence")
    wall = Entry(WALL,id,gap.a,gap.b)
    forward = close_arc(entries,j,i,wall)
    reverse = close_arc(entries,i,j,reverse_entry(wall))
    forward,reverse
end

function split_face(g::Geometry,f::Face,gap::Gap,id::Int)
    d = direction(gap)
    a,b = locate(g,f,gap.a,d),locate(g,f,gap.b,-d)
    isnothing(a) && error("gap origin has no entering visit: $(gap.a)")
    isnothing(b) && error("gap end has no entering visit: $(gap.b)")
    split_face(f,gap,a,b,id)
end

function clipped_frame(g::Geometry,x)
    a,b,c,d = g.frame
    (a,(x,b[2]),(x,c[2]),d)
end

frame_edge(a,b,id) = Entry(FRAME,id,frame_contact(a,id),frame_contact(b,id))

function open_root(g::Geometry,lo,hi,extreme)
    r = chain_contact(g,extreme,clamp(extreme+1,lo+1,hi))
    a,b,c,d = clipped_frame(g,r.point[1])
    entries = Entry[frame_edge(a,b,1),Entry(FRAME,2,frame_contact(b,2),r)]
    branches = Int[t for t in (lo,hi) if t != extreme]
    # Sweep clockwise from the downward ray through the left half-plane.
    sort!(branches;by=t->begin
        p = vertex(g,extreme+sign(t-extreme))
        (p[2]-r.point[2])/(r.point[1]-p[1])
    end,alg=MergeSort)
    for tip in branches
        e = bank(g,extreme,tip)
        push!(entries,e,reverse_entry(e))
    end
    append!(entries,[Entry(FRAME,2,r,frame_contact(c,2)),frame_edge(c,d,3),frame_edge(d,a,4)])
    Face(entries)
end

polygon_root(g::Geometry) = Face([bank(g,0,edge_count(g))])
