export potential_2d, potential_2d!, multipole_2d_potential, potential_2d_direct
export compute_multipole_moment_2d, compute_multipole_moments_2d, compute_multipole_moments_and_mass_2d
export G_2d, delta


function compute_multipole_moment_2d(x, x̄, m, p)
    a = zero(eltype(x))
    for i in eachindex(x, m)
        dx = x[i] - x̄
        a += m[i] * (dx^p)
    end
    a / p
end

function compute_multipole_moments_2d(x::Vector{Complex{T}}, x̄::Complex{T}, m::Vector{T}, k::Int) where T
    a = zeros(Complex{T}, k)
    @inbounds for i in eachindex(x, m)
        dx = x[i] - x̄
        dp = dx
        mi = m[i]
        for p in 1:k
            a[p] += mi * dp / p
            dp *= dx
        end
    end
    a
end


function compute_multipole_moments_and_mass_2d(x::Vector{Complex{T}}, x̄::Complex{T}, m::Vector{T}, k::Int) where T
    a = zeros(Complex{T}, k)
    mass = zero(T)
    @inbounds for i in eachindex(x, m)
        dx = x[i] - x̄
        dp = dx
        mi = m[i]
        for p in 1:k
            a[p] += mi * dp / p
            dp *= dx
        end
        mass += mi
    end
    a, mass
end

function compute_multipole_moments_and_mass_2d!(q::QuadNode{T}, k::Int) where T
    q.moments = zeros(Complex{T}, k)
    q.mass = zero(T)
    x = q.points
    x̄ = q.center
    m = q.masses
    @inbounds for i in eachindex(x, m)
        dx = x[i] - x̄
        dp = dx
        mi = m[i]
        for p in 1:k
            q.moments[p] += mi * dp / p
            dp *= dx
        end
        q.mass += mi
    end
end


G_2d(x,y) = log(abs(x-y))/(2π)

# we don't use this function in practice

function multipole_2d_potential(x, y, m, x̄, k)
    m̄ = sum(m)
    ϕ = zero(y)
    for i in eachindex(y)
        t = m̄ * G_2d(x̄,y[i])
        for p=1:k
            t -= real(inv(2π * (y[i] - x̄)^p) * compute_multipole_moment_2d(x, x̄, m, p))
        end
        ϕ[i] = t
    end
    ϕ
end

# compute potentials at a vector
const INV2PI = 1 / (2π)

function potential_2d(a::Vector{Complex{T}}, y::Vector{Complex{T}}, x̄::Complex{T}, m̄::T, k::Int) where T
    ϕ = Vector{T}(undef, length(y))
    @inbounds for i in eachindex(y)
        dy = y[i] - x̄
        t = m̄ * G_2d(x̄, y[i])
        invdy = inv(dy)
        invpow = invdy
        for p in 1:k
            t -= real(a[p] * invpow) * INV2PI
            invpow *= invdy
        end
        ϕ[i] = t
    end
    ϕ
end

function potential_2d!(ϕ, a::Vector{Complex{T}}, y::Vector{Complex{T}}, x̄::Complex{T}, m̄::T, k::Int) where T
    @inbounds for i in eachindex(y)
        dy = y[i] - x̄
        t = m̄ * G_2d(x̄, y[i])
        invdy = inv(dy)
        invpow = invdy
        for p in 1:k
            t -= real(a[p] * invpow) * INV2PI
            invpow *= invdy
        end
        ϕ[i] += t
    end
    ϕ
end

# compute potentials at a single point
function potential_2d(a, y::T, x̄, m̄, k) where T<:Complex
    ϕ = 0.0
    ϕ = m̄ * G_2d(x̄,y)
    for p=1:k
        ϕ -= real(inv(2π * (y - x̄)^p) * a[p])
    end
    ϕ
end

# compute potentials directly at a vector

function potential_2d_direct(x, y::Vector{Complex{T}}, m) where T
    ϕ = zero(y)
    @inbounds for i in eachindex(y)
        for j in eachindex(x)
            if y[i] ≠ x[j]
                ϕ[i] += m[j] * G_2d(y[i], x[j])
            end
        end
    end
    ϕ
end

function potential_2d_direct!(ϕ, x, y::Vector{Complex{T}}, m) where T
    @inbounds for i in eachindex(y)
        for j in eachindex(x)
            if y[i] ≠ x[j]
                ϕ[i] += m[j] * G_2d(y[i], x[j])
            end
        end
    end
    ϕ
end

# compute potentials directly at a single point

function potential_2d_direct(x, y::Complex{T}, m) where T
    ϕ = 0.0
    for j in eachindex(x)
        if y ≠ x[j]
            ϕ += m[j] * G_2d(y, x[j])
        end
    end
    ϕ
end


function delta(x, y, x̄)
    t = 0
    for i in eachindex(y)
        for j in eachindex(x)
            t = max(t, abs(x[j]-x̄)/abs(y[i]-x̄))
        end
    end
    t
end

