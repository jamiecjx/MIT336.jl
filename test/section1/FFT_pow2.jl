@testset "FFT and IFFT pow2" begin
    N = 1024
    x = randn(ComplexF64, N)
    dftx = dft(x)

    tol = 1e-10
    @test norm(dftx - fft_pow2_rec(x)) < tol
    @test norm(dftx - fft_pow2_it(x)) < tol
    idftx = idft(x ./ N)
    @test norm(idftx - ifft_pow2_rec(x ./ N)) < tol
    @test norm(idftx - ifft_pow2_it(x ./ N)) < tol
    
    @test norm(dftx - fft_pow2_it!(x)) < tol
    ifft_pow2_it!(x)
    @test norm(idftx - ifft_pow2_it!(x ./ N)) < tol
end

