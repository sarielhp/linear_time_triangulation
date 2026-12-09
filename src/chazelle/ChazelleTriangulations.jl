module ChazelleTriangulations

import ..SampledWallTriangulations
const S = SampledWallTriangulations

export triangulate, decompose_chain

include("core.jl")
include("oracle.jl")
include("merge.jl")
include("hierarchy.jl")
include("output.jl")

end
