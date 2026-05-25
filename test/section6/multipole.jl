@testset "Low-rank approximation via multipole" begin
    M = 100
    N = 200
    y = rand(ComplexF64, M)
    x = rand(ComplexF64, N) .+ 6
    x̄ = sum(x)/N
    m̄ = N

    G = [G_2d.(y[i], x[j]) for i=1:M, j=1:N]

    tol = 1e-12
    k = 14
    @test norm(multipole_2d_potential(x, y, ones(N), x̄, k) - G * ones(N)) < tol
    @test norm(multipole_2d_potential(x, y, ones(N), 6.5+0.5*im, k) - G * ones(N)) < tol

    a = compute_multipole_moments_2d(x, x̄, ones(N), k)
    @test norm(potential_2d(a, y, x̄, m̄, k) - G * ones(N)) < tol
    @test abs(a[5] - compute_multipole_moment_2d(x, x̄, ones(N), 5)) < tol
end