# naive DFT in O(N^2) time
export dft, idft

function dft(f, N)
    @assert length(f) == N "length does not match N"
    f̂ = zeros(ComplexF64, N)
    @inbounds for k=0:N-1, n=0:N-1
        f̂[k+1] += f[n+1] * cispi(-2*k*n/N)
    end
    f̂ ./ N
end
dft(f) = dft(f, length(f))

function idft(f̂, N)
    @assert length(f̂) == N "length does not match N"
    f = zeros(ComplexF64, N)
    @inbounds for k=0:N-1, n=0:N-1
        f[k+1] += f̂[n+1] * cispi(2*k*n/N)
    end
    f
end
idft(f̂) = idft(f̂, length(f̂))

# cache for small matrices
const DFT_CACHE = Dict{Tuple{Int,Bool}, Matrix{ComplexF64}}()
const DFT_CACHE_MAX = 32

function dft_mat(N::Int; normalized=true)
    if N > DFT_CACHE_MAX
        V = Matrix{ComplexF64}(undef, N, N)
        @inbounds for k=0:N-1, n=0:N-1
            V[k+1,n+1] = cispi(-2*k*n/N)
        end
        if normalized
            V ./= N
        end
        return V
    end
    key = (N, normalized)
    V = get(DFT_CACHE, key, nothing)
    if V !== nothing
        return V
    end

    V = Matrix{ComplexF64}(undef, N, N)
    @inbounds for k=0:N-1, n=0:N-1
        V[k+1,n+1] = cispi(-2*k*n/N)
    end
    if normalized
        V ./= N
    end
    DFT_CACHE[key] = V
    return V
end