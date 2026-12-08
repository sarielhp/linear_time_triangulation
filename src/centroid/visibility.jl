struct Portion
    a::Contact
    b::Contact
    carrier::Int    # Original edge, negative frame side, or zero for a wall.
end

function expand!(out::Vector{Portion},g::Geometry,e::Entry)
    if e.kind != BANK
        push!(out,Portion(e.a,e.b,e.kind == FRAME ? -e.id : 0))
        return out
    end
    edges = edge_span(e)
    a,b = e.a.parameter,e.b.parameter
    lo,hi = minmax(a,b)
    for i in (e.id == 1 ? edges : Iterators.reverse(edges))
        x,y = max(lo,i-1),min(hi,i)
        e.id == -1 && ((x,y) = (y,x))
        push!(out,Portion(chain_contact(g,x,i),chain_contact(g,y,i),i))
    end
    out
end

function expand(g::Geometry,f::Face)
    out = Portion[]
    for e in f.entries
        expand!(out,g,e)
    end
    out
end

function take_nearer(best,hit,d)
    isnothing(hit) && return best
    isnothing(best) && return hit
    offset = d*(hit.point[2]-best.point[2])
    # At a chain/frame attachment retain the chain parameter on ties.
    offset < 0 || (offset == 0 && on_chain(hit) && !on_chain(best)) ? hit : best
end

function nonvertical_contact(g::Geometry,s::Portion,x)
    s.carrier > 0 ? chain_at_x(g,s.carrier,x) : frame_contact((x,s.a.point[2]),-s.carrier)
end

function clip_contact(s::Portion,p,d)
    s.a.point[1] == p[1] || return nothing
    a,b = s.a.point[2] <= s.b.point[2] ? (s.a,s.b) : (s.b,s.a)
    y = clamp(p[2],a.point[2],b.point[2])
    d*(y-p[2]) >= 0 || return nothing
    y == a.point[2] && return a
    y == b.point[2] && return b
    Contact(p,s.carrier,Scalar(0))
end

function strict_endpoints(s::Portion,p,d)
    s.a.point[1] == p[1] || return nothing
    a = d*(s.a.point[2]-p[2]) > 0 ? s.a : nothing
    b = d*(s.b.point[2]-p[2]) > 0 ? s.b : nothing
    take_nearer(a,b,d)
end

function portion_hit(g::Geometry,s::Portion,p,d;inclusive=false)
    a,b = s.a.point,s.b.point
    if a[1] == b[1]
        return inclusive ? clip_contact(s,p,d) : strict_endpoints(s,p,d)
    end
    min(a[1],b[1]) <= p[1] <= max(a[1],b[1]) || return nothing
    hit = nonvertical_contact(g,s,p[1])
    offset = d*(hit.point[2]-p[2])
    offset > 0 || (inclusive && offset == 0) ? hit : nothing
end

function original_edge_hit(g::Geometry,i,p,d)
    a,b = g.vertices[i],g.vertices[i+1]
    min(a[1],b[1]) <= p[1] <= max(a[1],b[1]) || return nothing
    hit = chain_at_x(g,i,p[1])
    d*(hit.point[2]-p[2]) > 0 ? hit : nothing
end

function inward_rays(segments)
    rays = Tuple{Contact,Int}[]
    for (i,s) in pairs(segments)
        p = s.a
        prev = segments[mod1(i-1,length(segments))]
        if !is_vertex(p)
            p = prev.b
            is_vertex(p) || continue
        end
        u,v = difference(s.b.point,p.point),difference(prev.a.point,p.point)
        for d in (-1,1)
            open_sector_contains(u,v,(0,d)) && push!(rays,(p,d))
        end
    end
    rays
end

function direct_hit(g::Geometry,segments,p,d;inclusive=false)
    best = nothing
    for s in segments
        best = take_nearer(best,portion_hit(g,s,p,d;inclusive),d)
    end
    best
end

struct FinishingIndex
    nonvertical::ParallelRays.Index{Scalar}
    endpoints::Vector{Contact}
end

function FinishingIndex(segments)
    lines = ParallelRays.Segment{Scalar}[]
    endpoints = Contact[]
    for (i,s) in pairs(segments)
        if s.a.point[1] == s.b.point[1]
            push!(endpoints,s.a,s.b)
        else
            push!(lines,ParallelRays.Segment(s.a.point,s.b.point,i))
        end
    end
    sort!(endpoints;by=p->p.point,alg=MergeSort)
    FinishingIndex(ParallelRays.Index(lines),endpoints)
end


function finishing_hit(g::Geometry,index::FinishingIndex,segments,p,d)
    candidate = ParallelRays.contact(index.nonvertical,p,d)
    best = isnothing(candidate) ? nothing : nonvertical_contact(g,segments[candidate.edge],p[1])
    i = d == 1 ? searchsortedlast(index.endpoints,Contact(p,0,Scalar(0));by=c->c.point)+1 :
        searchsortedfirst(index.endpoints,Contact(p,0,Scalar(0));by=c->c.point)-1
    if checkbounds(Bool,index.endpoints,i) && index.endpoints[i].point[1] == p[1]
        return take_nearer(best,index.endpoints[i],d)
    end
    best
end
