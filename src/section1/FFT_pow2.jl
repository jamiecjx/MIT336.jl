# FFT for powers of two
export fft_pow2_rec, fft_pow2_it
export fft_pow2_it!
export ifft_pow2_rec, ifft_pow2_it
export ifft_pow2_it!

function fft_pow2_rec(f, N)
    @assert ispow2(N) "length must be a power of 2"
    if N == 1
        return f
    end
    fft_even = fft_pow2_rec(f[1:2:end], N ÷ 2)
    fft_odd = fft_pow2_rec(f[2:2:end], N ÷ 2)
    ω = cispi(-2/N)
    twiddle = 1.0 + 0.0im
    f̂ = zeros(ComplexF64, N)
    @inbounds for k=1:N÷2
        t = twiddle * fft_odd[k]
        f̂[k] = fft_even[k] + t
        f̂[k+N÷2] = fft_even[k] - t
        twiddle *= ω
    end
    f̂ ./ 2
end

function fft_pow2_it(f, N)
    @assert ispow2(N) "length must be a power of 2"
    f̂ = zeros(ComplexF64, N)
    j = 0
    for k=0:N-1
        f̂[k+1] = f[j+1]
        m = N ÷ 2
        while m ≥ 1 && j ≥ m # increment j by one in reverse bits
            j -= m
            m >>= 1
        end
        j += m
    end
    l = 2
    while l ≤ N
        ω = cispi(-2/l)
        for i=1:l:N
            twiddle = 1.0+0.0im
            for j=0:(l÷2)-1
                u = f̂[i+j]
                v = f̂[i+j+l÷2] * twiddle
                f̂[i+j] = u + v
                f̂[i+j+l÷2] = u - v
                twiddle *= ω
            end
        end
        l *= 2
    end
    f̂ ./ N
end

function fft_pow2_it!(f, N)
    @assert ispow2(N) "length must be a power of 2"
    j = 0
    for k=0:N-1
        if k < j
            f[k+1], f[j+1] = f[j+1], f[k+1]
        end
        m = N ÷ 2
        while m ≥ 1 && j ≥ m # increment j by one in reverse bits
            j -= m
            m >>= 1
        end
        j += m
    end
    l = 2
    while l ≤ N
        ω = cispi(-2/l)
        for i=1:l:N
            twiddle = 1.0+0.0im
            for j=0:(l÷2)-1
                u = f[i+j]
                v = f[i+j+l÷2] * twiddle
                f[i+j] = u + v
                f[i+j+l÷2] = u - v
                twiddle *= ω
            end
        end
        l *= 2
    end
    f ./= N
    f
end

ifft_pow2_rec(f̂, N) = conj.(fft_pow2_rec(conj.(f̂), N)) .* N
ifft_pow2_it(f̂, N) = conj.(fft_pow2_it(conj.(f̂), N)) .* N
function ifft_pow2_it!(f̂, N)
    @inbounds for i=1:N
        f̂[i] = conj(f̂[i]) * N
    end
    fft_pow2_it!(f̂, N)
    @inbounds for i=1:N
        f̂[i] = conj(f̂[i])
    end
    f̂
end

fft_pow2_rec(f) = fft_pow2_rec(f, length(f))
fft_pow2_it(f) = fft_pow2_it(f, length(f))
fft_pow2_it!(f) = fft_pow2_it!(f, length(f))
ifft_pow2_rec(f̂) = ifft_pow2_rec(f̂, length(f̂))
ifft_pow2_it(f̂) = ifft_pow2_it(f̂, length(f̂))
ifft_pow2_it!(f̂) = ifft_pow2_it!(f̂, length(f̂))