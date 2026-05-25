@testset "DFT and IDFT" begin
    N = 10
    x = (0:N-1) * 2π/N
    dft_sin_true = zeros(ComplexF64, N); dft_sin_true[2] = -0.5im; dft_sin_true[end] = 0.5im

    tol = 1e-12
    @test norm(dft(sin.(x)) .- dft_sin_true) < tol
    @test norm(idft(dft_sin_true) .- sin.(x)) < tol

    N = 100
    x = randn(ComplexF64, N)
    @test norm(dft(idft(x)) .- x) < tol
    @test norm(idft(dft(x)) .- x) < tol
end
