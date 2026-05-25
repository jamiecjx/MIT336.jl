# FFT for general N as good as I can get it

export fft_rec, fft_it, fft_it!
export ifft_rec, ifft_it, ifft_it!

function fft_rec(f, N; primes=Primes.factor(Vector, N), level=0)
    @assert length(f) == N "length of f does not match N"
    if N == 1
        return f
    end
    p = primes[end-level]
    subffts = Matrix{ComplexF64}(undef, p, N÷p)
    @inbounds for i=1:p
        subffts[i,:] = fft_rec(f[i:p:end], N ÷ p; primes, level=level+1)
    end
    ω = cispi(-2/N)
    @inbounds for j=2:p
        twiddle = 1.0 + 0.0im
        ωj = ω^(j-1)
        for k=1:N÷p
            subffts[j,k] *= twiddle
            twiddle *= ωj
        end
    end
    f̂ = Vector{ComplexF64}(undef, N)
    V = dft_mat(p)
    @inbounds for j=0:p-1, k=1:N÷p
        t = 0.0 + 0.0im
        for i=1:p
            t += V[j+1,i] * subffts[i,k]
        end
        f̂[k+j*(N ÷ p)] = t
    end
    f̂
end

function fft_it(f, N)
    @assert length(f) == N "length of f does not match N"
    f̂ = Vector{ComplexF64}(undef, N)
    primes = Primes.factor(Vector,N)
    temp = zero(primes)
    for k=0:N-1
        j = 0
        b = 1
        for i=length(primes):-1:1
            j += temp[i] * b
            b *= primes[i]
        end
        f̂[k+1] = f[j+1]
        temp[1] += 1
        j = 1
        while j < length(primes) && temp[j] ≥ primes[j]
            temp[j] = 0
            j += 1
            temp[j] += 1
        end
    end
    for (p,l) in zip(primes, cumprod(primes))
        ω = cispi(-2/l)
        V = dft_mat(p)
        @inbounds for i=1:l:N
            for j=2:p
                twiddle = 1.0 + 0.0im
                ωj = ω^(j-1)
                for k=0:l÷p-1
                    f̂[i+k+(j-1)*(l÷p)] *= twiddle
                    twiddle *= ωj
                end
            end
            subfft = f̂[i:i+l-1]
            for j=1:p
                for k=0:l÷p-1
                    t = 0.0 + 0.0im
                    for i=1:p
                        t += V[j,i] * subfft[1+k+(i-1)*l÷p]
                    end
                    f̂[i+k+(j-1)*(l÷p)] = t
                end
            end
        end
    end
    f̂
end


function fft_it!(f, N)
    @assert length(f) == N "length of f does not match N"
    primes = Primes.factor(Vector,N)
    temp = zero(primes)
    g = Vector{ComplexF64}(undef, N)
    for k=0:N-1
        j = 0
        b = 1
        for i=length(primes):-1:1
            j += temp[i] * b
            b *= primes[i]
        end
        g[k+1] = f[j+1]
        temp[1] += 1
        j = 1
        while j < length(primes) && temp[j] ≥ primes[j]
            temp[j] = 0
            j += 1
            temp[j] += 1
        end
    end
    copy!(f,g)
    for (p,l) in zip(primes, cumprod(primes))
        ω = cispi(-2/l)
        V = dft_mat(p)
        @inbounds for i=1:l:N
            for j=2:p
                twiddle = 1.0 + 0.0im
                ωj = ω^(j-1)
                for k=0:l÷p-1
                    f[i+k+(j-1)*(l÷p)] *= twiddle
                    twiddle *= ωj
                end
            end
            subfft = f[i:i+l-1]
            for j=1:p
                for k=0:l÷p-1
                    t = 0.0 + 0.0im
                    for i=1:p
                        t += V[j,i] * subfft[1+k+(i-1)*l÷p]
                    end
                    f[i+k+(j-1)*(l÷p)] = t
                end
            end
        end
    end
    f
end

ifft_rec(f̂, N) = conj.(fft_rec(conj.(f̂), N)) .* N
ifft_it(f̂, N) = conj.(fft_it(conj.(f̂), N)) .* N
function ifft_it!(f̂, N)
    @inbounds for i=1:N
        f̂[i] = conj(f̂[i]) * N
    end
    fft_it!(f̂, N)
    @inbounds for i=1:N
        f̂[i] = conj(f̂[i])
    end
    f̂
end

fft_rec(f) = fft_rec(f, length(f))
fft_it(f) = fft_it(f, length(f))
fft_it!(f) = fft_it!(f, length(f))
ifft_rec(f̂) = ifft_rec(f̂, length(f̂))
ifft_it(f̂) = ifft_it(f̂, length(f̂))
ifft_it!(f̂) = ifft_it!(f̂, length(f̂))

