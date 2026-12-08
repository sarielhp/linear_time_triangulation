module EmbeddedGraphs

import BasicPlanarGraphs
const BPG=BasicPlanarGraphs
include("Reference.jl")
const Edge=BPG.IncidenceEdge
const Graph=BPG.SimplifiedEmbedding

"""Incidence-preserving simplification; O(n+m+U), including validation."""
simplify(rotations,edges;kwargs...)=BPG.simplify_embedding(rotations,edges;kwargs...)

"""Deterministic sparse-ID simplification. Both legacy rank choices now use
the library's sorting/binary-search implementation, with O(n+m log(m+2)) work.
"""
function simplify_sparse(rotations,edges;rank_backend::Symbol=:hash)
    rank_backend in (:hash,:binary) || throw(ArgumentError("incidence ranks must be :hash or :binary"))
    BPG.simplify_embedding_sparse(rotations,edges)
end

"""Independent pairwise reference for tests; never used by the default path."""
function scan_simplify(rotations,edges;kwargs...)
    converted=[Reference.Edge(e.u,e.v,e.at_u,e.at_v) for e in edges]
    result=Reference.scan_simplify(rotations,converted;kwargs...)
    Graph(result.neighbors,result.incidences)
end

end
