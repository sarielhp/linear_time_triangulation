module LinearTimeTriangulations

include("centroid/SampledWallTriangulations.jl")
include("di/DITriangulations.jl")

"""Centroid cuts and two-scan rays (manuscript 142)."""
module Centroid
import ..SampledWallTriangulations as S

triangulate(vertices; kwargs...) = S.triangulate(vertices; kwargs..., strategy=:centroid)
decompose_chain(vertices; kwargs...) = S.decompose_chain(vertices; kwargs..., strategy=:centroid)
end

"""Our implementation of Dallant and Iacono's algorithm."""
const DI = DITriangulations
export Centroid, DI
end
