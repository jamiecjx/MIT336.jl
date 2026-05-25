using Pkg
Pkg.activate("./MIT336/")
using MIT336, LinearAlgebra

N = 10000
capacity = 8
levels = ceil(Int, log2(N/capacity)/2)
x = rand(ComplexF64, N)
Q = QuadNode(0.5+0.5*im, 0.5); Q.points = x; Q.masses = ones(Float64, length(x))
Q.indices = 1:N

k=25

# @time direct_all = potential_2d_direct(x, x, ones(length(x)))
@time refine_multipole_moments!(Q, k, levels)
@time build_lists!(Q)
@time fmm_all = eval_potential_all(Q, levels, k);

display(norm(direct_all - fmm_all)/norm(direct_all))


# using Profile
# using Profile.Allocs

# Profile.clear()
# @profile refine_multipole_moments!(Q, k, levels)
# Profile.print(format=:flat)