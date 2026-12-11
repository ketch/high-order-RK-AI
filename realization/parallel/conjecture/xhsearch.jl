# Stage-deletion continuation (as hsearch.jl) carried out in extended precision (Float64x4, MultiFloats, ~64 digits):
# float64 Levenberg-Marquardt cannot follow the order-12 solution set (see NOTES.md, Section 4), while LM on the normal
# equations in Float64x4 converges from 1e-8 perturbations of GBS(2,...,12).
# Start: GBS(GBS_NS) exactly on the target widths plus one slot at `nextra` random steps; D = one random stage at each
# over-full step; o0 = the outgoing coefficients of D (b_D and the columns a_(i,D)). Homotopy t = TSTEP, 2 TSTEP, ..., 1:
# solve [r(z); o(z) - (1-t) o0] = 0 by LM with tiny damping (at most STEPIT iterations per t, stop below 1e-40); at
# t = 1 the stages D have no influence; then delete D and run LM on the target schedule (FINALIT iterations).
# Usage: julia -t1 --project=ENV_MF xhsearch.jl p target_widths k outdir [seed]   (env GBS_NS, TSTEP, STEPIT, FINALIT)
using LinearAlgebra, Random, Printf, MultiFloats
include(joinpath(@__DIR__, "lincond.jl")); include(joinpath(@__DIR__, "gbs.jl"))
p = parse(Int, ARGS[1]); target = parse.(Int, split(ARGS[2], ",")); k = parse(Int, ARGS[3]); outdir = ARGS[4]
seed = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 1
mkpath(outdir)
const GNS = parse.(Int, split(get(ENV, "GBS_NS", "2,4,6,8,10,12"), ","))
const FINALIT = parse(Int, get(ENV, "FINALIT", "40"))
const TS = collect(range(0.05, 1.0, step = parse(Float64, get(ENV, "TSTEP", "0.05")))); const STEPIT = parse(Int, get(ENV, "STEPIT", "8"))
T = Float64x4
nslots = sum(n - 1 for n in GNS); nextra = nslots - sum(target)
st, stepT, freeT = schedule_free(target); LT = LinCond(p, st, freeT); ntT = ncond(LT)
rng = MersenneTwister(hash((seed, k, "xhom")))
over = sort(randperm(rng, length(target))[1:nextra])
widths = copy(target); widths[over] .+= 1
res = gbs_start(GNS, widths, rng; sig_extra = 0.0, jitter = 0.9)
res === nothing && error("layout failed")
A, b, step = res; s = length(b)
_, _, free = schedule_free(widths); L = LinCond(p, s, free); nz = nunk(L); nt = ncond(L)
D = [rand(rng, findall(==(lv), step)) for lv in over]
od = Int[]
for (e, (i, j)) in enumerate(free)
    j in D && push!(od, e)
end
append!(od, length(free) .+ D)
tag = "p$(p)lin_w$(join(target, ""))_xhom$(join(GNS, "-"))_seed$(seed)_k$(k)"
logf = open(joinpath(outdir, "log_$(tag).txt"), "w")
lg(x) = (println(logf, x); flush(logf); println(x); flush(stdout))
lg("# extended-precision deletion continuation: p=$p target $target, GBS $GNS, over-full steps $over, D = $D ($(length(od)) outgoing coefficients)")

# LM on the normal equations in T; resid!(r, z) and jac!(r, J, z) fill residual / Jacobian
function lm(z, resid!, jac!, nres, maxit; lam0 = 1e-20, stopfrac = 0.01, tol = 1e-60, label = "")
    r = zeros(T, nres); J = zeros(T, nres, length(z)); rt = zeros(T, nres); lam = T(lam0)
    jac!(r, J, z); f = norm(r); it = 0
    for outer it in 1:maxit
        G = J' * J; g = J' * r; Dg = Diagonal(max.(diag(G), maximum(diag(G)) * T(1e-30)))
        acc = false; fnew = f
        for _ in 1:40
            C = cholesky(Symmetric(G + lam * Dg); check = false)
            if issuccess(C)
                zt = z .- (C \ g); resid!(rt, zt); ft = norm(rt)
                if ft < f
                    z = zt; fnew = ft; acc = true; lam = max(lam / 100, T(1e-60)); break
                end
            end
            lam *= 10
        end
        rel = acc ? (f - fnew) / f : 0.0
        f = fnew
        @printf(logf, "   %s it %2d  2-norm %.3e  lam %.0e\n", label, it, Float64(f), Float64(lam)); flush(logf)
        (!acc || rel < stopfrac || f < tol) && break
        jac!(r, J, z)
    end
    z, Float64(f)
end
z = T.(vcat([A[i, j] for (i, j) in free], b))
rb = zeros(T, nt); Jb = zeros(T, nt, nz)
t0 = time()
o0 = copy(z[od])
for tt in TS
    tgt = (1 - T(tt)) .* o0
    resid!(r, z) = (residual!(view(r, 1:nt), L, z); r[nt+1:end] .= z[od] .- tgt; r)
    function jac!(r, J, z)
        resjac!(rb, Jb, L, z); r[1:nt] .= rb; r[nt+1:end] .= z[od] .- tgt
        J[1:nt, :] .= Jb; J[nt+1:end, :] .= 0
        for (q, e) in enumerate(od)
            J[nt+q, e] = 1
        end
    end
    zz, ff = lm(z, resid!, jac!, nt + length(od), STEPIT; stopfrac = 0.0, tol = 1e-40, label = "t=$tt"); global z = zz
    lg(@sprintf("t=%.3f  2-norm %.2e  max|r| %.2e  max|o| %.2e  (%.0f s)", tt, ff, Float64(maximum(abs, residual!(zeros(T, nt), L, z))),
                Float64(maximum(abs, z[od])), time() - t0))
end
Az, bz = unpack(L, z); keep = setdiff(1:s, D)
@assert [step[i] for i in keep] == stepT
zT = vcat([Az[keep[i], keep[j]] for (i, j) in freeT], bz[keep])
lg(@sprintf("after deletion: max|r| %.2e", Float64(maximum(abs, residual!(zeros(T, ntT), LT, zT)))))
residT!(r, z) = residual!(r, LT, z)
jacT!(r, J, z) = resjac!(r, J, LT, z)
zf, ff = lm(zT, residT!, jacT!, ntT, FINALIT; stopfrac = 0.0, label = "final")
rmax = Float64(maximum(abs, residual!(zeros(T, ntT), LT, zf)))
lg(@sprintf("final max|r| %.3e  max|z| %.3g  (%.0f s)", rmax, Float64(maximum(abs, zf)), time() - t0))
open(joinpath(outdir, "pt_$(tag).txt"), "w") do io      # Float64x4 point, 40 digits, x layout
    setprecision(BigFloat, 256)
    foreach(v -> println(io, string(BigFloat(v))), z_to_x(LT, zf))
end
close(logf)
