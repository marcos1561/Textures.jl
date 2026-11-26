using Textures, Grids, StaticArrays, LinearAlgebra, Random, Test

@testset "Textures.jl" begin
    include("data.jl")
    include("links.jl")
    include("binning.jl")
    include("tensors.jl")
    include("analysis.jl")
    include("python_reference.jl")
    include("performance.jl")
    include("plotting.jl")
end
