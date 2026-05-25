using MIT336
using LinearAlgebra
using Test

@testset "MIT336 section 1" begin
    include("section1/DFT.jl")
    include("section1/FFT_pow2.jl")
    include("section1/FFT.jl")
end

@testset "MIT336 section 6" begin
    include("section6/multipole.jl")
end