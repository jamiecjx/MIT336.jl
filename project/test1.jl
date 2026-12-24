using InfiniteArrays, ClassicalOrthogonalPolynomials, LinearAlgebra, ContinuumArrays, Plots
using BandedMatrices, FillArrays, BenchmarkTools, Printf

const T = ChebyshevT()
const x = axes(T,1)
const D = Derivative(x)
const onefun = T * vcat(1,zeros(∞))
const zerofun = T * zeros(∞)
const idenfun = expand(T, identity)
# -u''(x) = f, u(±1) = 0




@inline const R(fun) = cumsum(fun)
@inline const Rt(fun) = dot(fun, onefun) * onefun - cumsum(fun)
@inline const Π(fun) = fun - 1/2 * dot(fun, onefun) * onefun


function precond_cont_CG(L,R,Rt,f; its=30, tol=100eps(Float64), info=true, return_residuals=false)
    B(f,g) = dot(f, L(g))
    vk = zerofun
    rk = Rt(f)
    pk = Rt(f)
    norm2rk = dot(rk, rk)
    T(f) = Π(Rt(L(R(Π(f)))))
    resnorms = Float64[]
    for k=1:its
        return_residuals && push!(resnorms, sqrt(norm2rk))
        if norm2rk < tol^2
            if info
                println("$k iterations required")
            end
            break
        end
        αk = norm2rk / B(R(pk), R(pk))
        vk1 = vk + αk * pk
        # @time rk1 = rk - αk * T(pk)
        f2 = Π(pk)
        f1 = R(f2)
        rk1 = rk - αk * Π(Rt(L(f1)))

        norm2rk1 = dot(rk1, rk1)
        βk = norm2rk1/norm2rk
        pk1 = rk1 + βk*pk

        vk = vk1
        rk = rk1
        pk = pk1
        norm2rk = norm2rk1
    end
    return_residuals ? (R(vk), resnorms) : R(vk)
end

function ancilliary_problem(R, Rt, L, f, w)
    η = R(Rt(L(R(w))))[1]
    μ = R(Rt(f))[1]
    α = μ/η 
    v = w * α
end

# ffun = expand(T, x -> 1-x^2)
# @inline L(fun) = T * (T \ (D^2 * fun))
# v2 = ancilliary_problem(R, Rt, L, ffun, idenfun)
# gfun = ffun - L(R(v2))
# @time u = precond_cont_CG(L,R,Rt,gfun; its=30) + R(v2)

# function solve_cg(R,Rt,L, ffun)

# end


function solve_cg(R, Rt, L, ffun; its=30, info=true, return_residuals=false)
    η = R(Rt(L(R(idenfun))))[1]
    μ = R(Rt(ffun))[1]
    α = μ/η
    v2 = idenfun * α
    Rv2 = R(v2)
    gfun = ffun - L(Rv2)
    if return_residuals
        u, resnorms = precond_cont_CG(L,R,Rt,gfun; its, info, return_residuals=true)
        (u + Rv2, resnorms)
    else
        precond_cont_CG(L,R,Rt,gfun; its, info) + Rv2
    end
end


ω = 100

ffun = expand(T, x -> ω * sin(ω*x))
cfun = expand(T, x -> sin(163x) + 1 + exp(x))
const cfun_const = expand(T, x -> sin(163x) + 1 + exp(x/2))
L(fun) = T / T \ (-D^2 * fun + cfun_const .* fun)
@inline const L_const(fun) = T / T \ (-D^2 * fun + cfun_const .* fun)


# @belapsed u = solve_cg(R,Rt,L, ffun; info=false)
u = solve_cg(R,Rt,L, ffun; info=false)

xv = -1:0.0001:1
plot(xv, u[xv], label="ω = $ω", title="function on [-1,1]")
savefig("thing1.pdf")


plot(0:399, abs.(u.args[2][1:400]), yscale=:log10, label="ω = $ω", title="coefficients")
savefig("thing11.pdf")



plot(yscale=:log10, xlabel="iteration count", ylabel="L2 residual")
ω = 10
ffun = expand(T, x -> ω * sin(ω*x))
u, res = solve_cg(R,Rt,L, ffun; info=false, return_residuals=true)
plot!(res, label="ω = $ω")
ω = 100
ffun = expand(T, x -> ω * sin(ω*x))
u, res = solve_cg(R,Rt,L, ffun; info=false, return_residuals=true)
plot!(res, label="ω = $ω")
ω = 1000
ffun = expand(T, x -> ω * sin(ω*x))
u, res = solve_cg(R,Rt,L, ffun; info=false, return_residuals=true)
plot!(res, label="ω = $ω")

savefig("thing2.pdf")


# plot(abs.(u.args[2].data), yaxis=:log10, yticks = 0.1 .^ 0:4:20)


# @time L(ffun)

# Rmat = T \ cumsum(T, dims=1)

# @time R(ffun)

# @time T * Rmat * ffun.args[2]
# @time Rmat * ffun.args[2]

using ClassicalOrthogonalPolynomials

p = 1000
C1 = Ultraspherical(1)
C2 = Ultraspherical(2)




function multiply_1d(i::Int, n::Int)
    if i == 1
        return BandedMatrix(FillArrays.Eye(n))
    else
        M = BandedMatrix(-i+1 => Fill(0.5,n-i+1), i-1 => Fill(0.5,n-i+1))
        for j=1:i-1
            M[i-j+1,j] += 0.5
        end
        return M
    end
end

function mult_mat(p, c)
    A = BandedMatrix(FillArrays.Zeros(p,p))
    for (i,ci) in enumerate(c)
        A += ci * multiply_1d(i,p)
    end
    A
end


using SemiseparableMatrices
n=40
AlmostBandedMatrix(BandedMatrix(0 => [1; 1:n-1], -1 => Fill(-1.0,n-1)), ApplyMatrix(*, [1; zeros(n-1)], Fill(1.0,1,n)))

function solve_usm_at_p(p, cfun_const, ffun)
    D2Mat = (C2 \ (D^2 * T))[1:p,1:p]
    S2S1Mat = (C2 \ T)[1:p,1:p]
    c_full = cfun_const.args[2].args[1]
    Cmat = mult_mat(p, c_full[1:min(end, p)])
    Lmat = -D2Mat + S2S1Mat * Cmat

    l, u = bandwidths(Lmat)
    bc_minus = T[-1, 1:p]
    bc_plus  = T[1, 1:p]

    # BCs at the top; operator rows 1:p-2 shift down to rows 3:p. The dense BC
    # rows split: in-band columns live in A, columns past the band come from the
    # rank-2 low-rank tail via triu(U*V, u_A+1).
    A = BandedMatrix(Zeros(p, p), (l+2, u))
    for i in 1:p-2, j in max(1, i-l):min(p, i+u)
        A[i+2, j] = Lmat[i, j]
    end
    for j in 1:min(p, 1+u)
        A[1, j] = bc_minus[j]
    end
    for j in 1:min(p, 2+u)
        A[2, j] = bc_plus[j]
    end

    U = zeros(p, 2); U[1,1] = 1.0; U[2,2] = 1.0
    V = vcat(bc_minus', bc_plus')
    Lalmost = AlmostBandedMatrix(A, ApplyMatrix(*, U, V))

    rhs = vcat(0.0, 0.0, (S2S1Mat * ffun.args[2][1:p])[1:p-2])

    Lalmost \ rhs
end

function solve_usm(cfun_const, ffun; tol=100eps(Float64), p_max=2^17, n_check=8)
    p = nextpow(2, max(64, length(cfun_const.args[2].args[1]) + n_check))
    local u
    while p ≤ p_max
        u = solve_usm_at_p(p, cfun_const, ffun)
        if maximum(abs, @view u[end-n_check+1:end]) < tol
            return u
        end
        p *= 2
    end
    error("USM did not resolve to tol=$tol within p ≤ $p_max")
end

println("\n  ω     |   CG (s)   |  USM (s)   |   p   | ‖u_cg - u_usm‖")
println("--------|------------|------------|-------|----------------")
for ω in (100, 500, 1000, 2000)
    ffun_ω = expand(T, x -> ω * sin(ω*x))

    u_cg, _ = solve_cg(R, Rt, L, ffun_ω; info=false, return_residuals=true)
    u_usm  = solve_usm(cfun_const, ffun_ω)
    p_used = length(u_usm)

    t_cg  = @belapsed solve_cg(R, Rt, L, $ffun_ω; info=false)
    t_usm = @belapsed solve_usm($cfun_const, $ffun_ω)

    err = norm(u_usm - u_cg.args[2][1:p_used])
    @printf("  %-5d | %10.4g | %10.4g | %5d | %10.3e\n", ω, t_cg, t_usm, p_used, err)
end