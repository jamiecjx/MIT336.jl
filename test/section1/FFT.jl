@testset "FFT and IFFT using general radix" begin
    N = 2*3*5*7*2*3
    x = randn(ComplexF64, N)
    dftx = dft(x)

    tol = 1e-10
    @test norm(dftx - fft_rec(x)) < tol
    @test norm(dftx - fft_it(x)) < tol
    idftx = idft(x ./ N)
    @test norm(idftx - ifft_rec(x ./ N)) < tol
    @test norm(idftx - ifft_it(x ./ N)) < tol
    
    @test norm(dftx - fft_it!(x)) < tol
    ifft_it!(x)
    @test norm(idftx - ifft_it!(x ./ N)) < tol
end

