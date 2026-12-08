module DITriangulations

import ..SampledWallTriangulations
const S = SampledWallTriangulations

export triangulate, decompose_chain

include("core.jl")
include("output.jl")

end
