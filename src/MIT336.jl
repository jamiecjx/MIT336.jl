module MIT336

using LinearAlgebra, Primes

include("section1/DFT.jl")
include("section1/FFT_pow2.jl")
include("section1/FFT.jl")


include("section6/multipole.jl")
include("section6/quadtree.jl")
include("section6/fmm_init.jl")
include("section6/fmm_eval.jl")
include("section6/fmm_utils.jl")

end # module MIT336
