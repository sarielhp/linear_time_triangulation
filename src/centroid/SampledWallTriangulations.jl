module SampledWallTriangulations

const REPO = normpath(joinpath(@__DIR__, "../.."))
include(joinpath(REPO, "lib/exact_geometry/ExactGeometry.jl"))
include(joinpath(REPO, "lib/local_incidence/LocalIncidence.jl"))
include(joinpath(REPO, "lib/parallel_rays/ParallelRays.jl"))
include(joinpath(REPO, "lib/embedded_graphs/EmbeddedGraphs.jl"))
include(joinpath(REPO, "lib/planar_partition/PlanarPartitions.jl"))
include(joinpath(REPO, "lib/monotone_triangulation/MonotoneTriangulation.jl"))

export triangulate, decompose_chain, query

include("boundary.jl")
include("visibility.jl")
include("query.jl")
include("graph.jl")
include("static_batch.jl")
include("centroid.jl")
include("search.jl")
include("hierarchy.jl")
include("output.jl")
include("entrypoints.jl")

end
