module Reference

"""An undirected edge with a distinct incidence ID at each endpoint."""
struct Edge
    u::Int
    v::Int
    at_u::Int
    at_v::Int
end

"""Simple adjacency lists and their matching incidence IDs, in supplied order.
Output arrays are fresh and should be treated as read-only after publication.
"""
struct Graph
    neighbors::Vector{Vector{Int}}
    incidences::Vector{Vector{Int}}
end

edge_key(e::Edge) = (min(e.u,e.v),max(e.u,e.v),min(e.at_u,e.at_v))
default_universe(edges) = maximum((max(e.at_u,e.at_v) for e in edges);init=0)

function validate_input(rotations,edges,universe_size)
    universe_size>=0 || throw(ArgumentError("negative incidence universe"))
    n=length(rotations);owner=zeros(Int,universe_size);opposite=zeros(Int,universe_size)
    for e in edges
        1<=e.u<=n && 1<=e.v<=n || throw(ArgumentError("invalid edge endpoint"))
        a,b=e.at_u,e.at_v
        1<=a<=universe_size && 1<=b<=universe_size && a!=b || throw(ArgumentError("invalid incidence ID"))
        owner[a]==owner[b]==0 || throw(ArgumentError("incidence belongs to more than one edge"))
        owner[a]=e.u;owner[b]=e.v;opposite[a]=b;opposite[b]=a
    end
    seen=falses(universe_size)
    for (v,rotation) in enumerate(rotations),id in rotation
        1<=id<=universe_size && owner[id]==v && !seen[id] ||
            throw(ArgumentError("foreign, misplaced, or repeated incidence"))
        seen[id]=true
    end
    all(owner[i]==0 || seen[i] for i in eachindex(owner)) || throw(ArgumentError("missing edge incidence"))
    owner,opposite
end

function build_result(rotations,owner,opposite,keep)
    incidences=[Int[id for id in rotation if keep[id]] for rotation in rotations]
    neighbors=[Int[owner[opposite[id]] for id in rotation] for rotation in incidences]
    Graph(neighbors,incidences)
end

"""Delete loops and retain one edge per unordered endpoint pair. Choose the
edge with the smallest incidence ID, independently of edge input order; filter
the supplied rotations without reordering surviving incidences.
"""
function simplify(rotations::AbstractVector{<:AbstractVector{Int}},edges::AbstractVector{Edge};
                  universe_size::Int=default_universe(edges))
    owner,opposite=validate_input(rotations,edges,universe_size)
    order=sortperm(edges;by=edge_key,alg=MergeSort);keep=falses(universe_size);previous=(0,0)
    for i in order
        e=edges[i];e.u==e.v && continue
        pair=minmax(e.u,e.v)
        pair==previous && continue
        keep[e.at_u]=keep[e.at_v]=true;previous=pair
    end
    build_result(rotations,owner,opposite,keep)
end

"""Same representative/rotation contract with arbitrary positive incidence IDs.
Relabel only supplied IDs in increasing order; no array uses the maximum ID.
"""
function simplify_sparse(rotations::AbstractVector{<:AbstractVector{Int}},edges::AbstractVector{Edge};rank_backend::Symbol=:hash)
    rank_backend in (:hash,:binary) || throw(ArgumentError("incidence ranks must be :hash or :binary"))
    ids=sort!(Int[id for e in edges for id in (e.at_u,e.at_v)];alg=MergeSort)
    # Equal IDs are adjacent; this pass never invokes a uniqueness hash table.
    count=0
    for id in ids
        count>0 && ids[count]==id && continue
        count+=1;ids[count]=id
    end
    resize!(ids,count)
    all(>(0),ids) || throw(ArgumentError("incidence IDs must be positive"))
    ranks=rank_backend==:hash ? Dict(id=>i for (i,id) in enumerate(ids)) : nothing
    function rank(id)
        i=isnothing(ranks) ? searchsortedfirst(ids,id) : get(ranks,id,0)
        1<=i<=length(ids) && ids[i]==id || throw(ArgumentError("foreign rotation incidence"))
        i
    end
    compact=[Edge(e.u,e.v,rank(e.at_u),rank(e.at_v)) for e in edges]
    order=[Int[rank(id) for id in rotation] for rotation in rotations]
    graph=simplify(order,compact;universe_size=length(ids))
    Graph(graph.neighbors,[Int[ids[i] for i in rotation] for rotation in graph.incidences])
end

"""Quadratic pairwise representative-selection reference; tests only."""
function scan_simplify(rotations::AbstractVector{<:AbstractVector{Int}},edges::AbstractVector{Edge};
                       universe_size::Int=default_universe(edges))
    owner,opposite=validate_input(rotations,edges,universe_size)
    keep=falses(universe_size)
    for e in edges
        e.u==e.v && continue
        pair=minmax(e.u,e.v);id=min(e.at_u,e.at_v)
        earlier=any(minmax(f.u,f.v)==pair && min(f.at_u,f.at_v)<id for f in edges)
        earlier && continue
        keep[e.at_u]=keep[e.at_v]=true
    end
    build_result(rotations,owner,opposite,keep)
end

end
