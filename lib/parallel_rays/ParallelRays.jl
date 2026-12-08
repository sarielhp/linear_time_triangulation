using QuickEnv # silent

module ParallelRays

export Segment, Contact, Index, contact, batch

struct Segment{T}
    a::Tuple{T,T}
    b::Tuple{T,T}
    edge::Int
end

struct Contact{T}
    point::Tuple{T,T}
    edge::Int
end

height(s,x)=s.a[2]+(x-s.a[1])*(s.b[2]-s.a[2])/(s.b[1]-s.a[1])

function adjacent_unique!(xs)
    used=0
    for x in xs
        if used==0 || xs[used]!=x
            used+=1;xs[used]=x
        end
    end
    resize!(xs,used)
end

struct Index{T}
    xs::Vector{T}
    offset::Int
    lists::Vector{Vector{Segment{T}}}
end

# Extracted from plans/whole-edge-guards/StaticEdges.jl. The generic service
# has no sketch, face, hierarchy, or target dependency. Inputs are copied.
function Index(segments::Vector{Segment{T}}) where T
    all(s->s.a[1]!=s.b[1],segments) || throw(ArgumentError("vertical segment"))
    xs=sort!([x for s in segments for x in (s.a[1],s.b[1])];alg=MergeSort)
    adjacent_unique!(xs)
    offset=nextpow(2,max(1,2length(xs)-1))
    lists=[Segment{T}[] for _ in 1:2offset]
    for s in segments
        a,b=minmax(s.a[1],s.b[1])
        lo=offset+2searchsortedfirst(xs,a)-2
        hi=offset+2searchsortedfirst(xs,b)-2
        while lo<=hi
            isodd(lo) && (push!(lists[lo],s);lo+=1)
            iseven(hi) && (push!(lists[hi],s);hi-=1)
            lo÷=2;hi÷=2
        end
    end
    for list in lists
        isempty(list) && continue
        a=maximum(min(s.a[1],s.b[1]) for s in list)
        b=minimum(max(s.a[1],s.b[1]) for s in list)
        @assert a<=b
        x=(a+b)/2
        sort!(list;by=s->(height(s,x),s.edge),alg=MergeSort)
    end
    Index(xs,offset,lists)
end

function first_in_list(list,p,direction)
    lo=1;hi=length(list)+1
    while lo<hi
        mid=(lo+hi)÷2;y=height(list[mid],p[1])
        before=direction==1 ? y<=p[2] : y<p[2]
        before ? (lo=mid+1) : (hi=mid)
    end
    i=direction==1 ? lo : lo-1
    1<=i<=length(list) || return nothing
    s=list[i]
    Contact((p[1],height(s,p[1])),s.edge)
end

function contact(index::Index,p,direction)
    direction in (-1,1) || throw(ArgumentError("direction must be -1 or 1"))
    isempty(index.xs) && return nothing
    first(index.xs)<=p[1]<=last(index.xs) || return nothing
    i=searchsortedlast(index.xs,p[1])
    atom=2i-Int(index.xs[i]==p[1]);cursor=index.offset+atom-1
    answer=nothing
    while cursor>0
        hit=first_in_list(index.lists[cursor],p,direction)
        if !isnothing(hit) && (isnothing(answer) || direction*(hit.point[2]-answer.point[2])<0)
            answer=hit
        end
        cursor÷=2
    end
    answer
end

batch(index::Index,rays)=[contact(index,p,d) for (p,d) in rays]
batch(segments::Vector{<:Segment},rays)=batch(Index(segments),rays)

end
