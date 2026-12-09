module LinearTimeTriangulations

include("centroid/SampledWallTriangulations.jl")
include("di/DITriangulations.jl")
include("chazelle/ChazelleTriangulations.jl")

"""Centroid cuts and two-scan separator-cage rays."""
module Centroid
import ..SampledWallTriangulations as S

triangulate(vertices; kwargs...) = S.triangulate(vertices; kwargs..., strategy=:centroid)
decompose_chain(vertices; kwargs...) = S.decompose_chain(vertices; kwargs..., strategy=:centroid)
end

"""Our implementation of Dallant and Iacono's (2026) algorithm."""
const DI = DITriangulations

"""Our implementation of Chazelle's (1991) deterministic linear-time algorithm."""
const Chazelle = ChazelleTriangulations

export Centroid, DI, Chazelle
end
