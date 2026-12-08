module PlanarPartitions

import BasicPlanarGraphs
export separator_partition, checked_partition

"""Validate lists/labels and separation in O(n+e); do not infer asymptotic size bounds."""
function checked_partition(graph,r::Int,result)
    n=BasicPlanarGraphs.Graphs.nv(graph)
    length(result.part_of)==n || throw(ArgumentError("partition label count mismatch"))
    labels=fill(-1,n)
    for (id,part) in enumerate(vcat([result.separator],result.parts))
        id==1 || 1<=length(part)<=r || throw(ArgumentError("empty or oversized part"))
        for v in part
            1<=v<=n || throw(ArgumentError("out-of-range partition vertex"))
            labels[v]==-1 || throw(ArgumentError("repeated partition vertex"))
            labels[v]=id-1
        end
    end
    all(>=(0),labels) || throw(ArgumentError("partition omitted a vertex"))
    labels==result.part_of || throw(ArgumentError("partition labels disagree with lists"))
    length(result.parts)<=2cld(n,r)+1 || throw(ArgumentError("too many partition parts"))
    for v in 1:n,w in BasicPlanarGraphs.neighbor_order(graph,v)
        labels[v]==0 || labels[w]==0 || labels[v]==labels[w] ||
            throw(ArgumentError("edge between partition parts"))
    end
    result
end

"""
    separator_partition(graph, r)

Given a BasicPlanarGraphs.PlanarGraph with original IDs 1:n, return the library's
separator, part lists, and part_of labels, after linear finite validation.
The library supplies O(n*(1+log(n/r))) time, O(n) space and O(n/sqrt(r)) removed
vertices for 1<=r<=n. Empty input accepts r>=1. Input is not mutated.
"""
function separator_partition(graph::BasicPlanarGraphs.PlanarGraph,r::Int)
    n=BasicPlanarGraphs.Graphs.nv(graph)
    r>=1 && (n==0 || r<=n) || throw(ArgumentError("invalid partition threshold"))
    checked_partition(graph,r,BasicPlanarGraphs.separator_partition(graph,r))
end

end # module
