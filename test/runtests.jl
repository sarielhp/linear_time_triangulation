using QuickEnv # silent
using Test
include("../src/LinearTimeTriangulations.jl")
include("corpus.jl")
include("validation.jl")
include("../bench/validate.jl")

module CentroidTests
using Test
using ..Corpus, ..Validation
const S = parentmodule(@__MODULE__).LinearTimeTriangulations.SampledWallTriangulations
include("lens.jl")
include("boundary.jl")
include("reference.jl")
include("static_batch.jl")
include("centroid.jl")
include("polygon_tests.jl")
end

module DITests
using Test
using ..Corpus, ..Validation, ..LinearValidation
const DI = parentmodule(@__MODULE__).LinearTimeTriangulations.DI
const S = DI.S
include("di_tests.jl")
end
