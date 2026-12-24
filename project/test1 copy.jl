using InfiniteArrays, ClassicalOrthogonalPolynomials, LinearAlgebra, ContinuumArrays, Plots
using QuasiArrays, LazyArrays
import InfiniteArrays.OneToInf, LazyArrays.CachedArray
const T = ChebyshevT()
const x = axes(T,1)
const D = Derivative(x)
const onefun = T * vcat(1,zeros(∞))
const zerofun = T * zeros(∞)
# -u''(x) = f, u(±1) = 0




@inline R(fun) = cumsum(fun)
@inline Rstar(fun) = integrate(fun) * onefun - cumsum(fun)
@inline Π(fun) = fun - 1/2 * integrate(fun) * onefun


function integrate(fun::ApplyQuasiVector{Float64, typeof(*), Tuple{ChebyshevT{Float64}, ApplyArray{Float64, 1, typeof(vcat), Tuple{Vector{Float64}, Zeros{Float64, 1, Tuple{OneToInf{Int64}}}}}}})
    println("apply")
    v = fun.args[2].args[1]
    t = 0
    for i in firstindex(v):2:lastindex(v)
        t += v[i] * 2/(1-(i-1)^2)
    end
    t
end

function integrate(fun::ApplyQuasiVector{Float64, typeof(*), Tuple{ChebyshevT{Float64}, CachedArray{Float64, 1, Vector{Float64}, Zeros{Float64, 1, Tuple{OneToInf{Int64}}}}}})
    println("cache")
    v = fun.args[2].data[1]
    t = 0
    for i in firstindex(v):2:lastindex(v)
        t += v[i] * 2/(1-(i-1)^2)
    end
    t
end


function precond_cont_CG(L,R,Rstar,f; its=30, tol=100eps(Float64))
    B(f,g) = dot(f, L(g))
    vk = zerofun
    rk = Rstar(f)
    pk = Rstar(f)
    T(f) = Π(Rstar(L(R(Π(f)))))
    norm2rk = dot(rk, rk)
    for k=1:its
        if norm2rk < tol^2
            println("$k iterations required")
            break
        end
        αk = norm2rk / B(R(pk), R(pk))
        vk1 = vk + αk * pk
        # @time tpk = T(pk)
        tpk = Π(Rstar(L(R(Π(pk)))))
        rk1 = rk - αk * tpk
        norm2rk1 = dot(rk1, rk1)
        βk = norm2rk1/norm2rk
        pk1 = rk1 + βk*pk

        vk = vk1
        rk = rk1
        pk = pk1
        norm2rk = norm2rk1
    end
    println(norm2rk)
    R(vk)
end

function ancilliary_problem(R, Rstar, L, f, w)
    η = R(Rstar(L(R(w))))[1]
    μ = R(Rstar(f))[1]
    α = μ/η 
    v = copy(w)
    v = v * α
end


w = expand(T, identity)
ffun = expand(T, x -> 1-x^2)
@inline L(fun) = T * (T \ (D^2 * fun))

v2 = ancilliary_problem(R, Rstar, L, ffun, w)
gfun = ffun - L(R(v2))
u = precond_cont_CG(L,R,Rstar,gfun; its=30) + R(v2)


ffun = expand(T, x -> sin(2x) + exp(x)/20)
const cfun_const = expand(T, x -> sin(3x) + 1 + exp(x/2))
@inline L(fun) = T / T \ (-diff(diff(fun; dims=1); dims=1) + cfun_const .* fun)

v2 = ancilliary_problem(R, Rstar, L, ffun, w)
gfun = ffun - L(R(v2))
@time u = precond_cont_CG(L,R,Rstar,gfun; its=30) + R(v2)

