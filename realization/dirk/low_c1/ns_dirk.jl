# NonlinearSolve.jl LevenbergMarquardt (geodesic acceleration, the project default) for DIRK order conditions.
# Usage: julia -t 1 --project=<env> ns_dirk.jl TABLE s FIXSPEC nstart seed tlimit outprefix
#   TABLE: tree table from `python3 write_table.py p TABLE` (lines: left right gamma; tree 0 = single node)
#   FIXSPEC: comma list of 0-based x indices with values, "i=v" (x = lower triangle of A row by row incl. diagonal,
#            then b), or "-" for none.  Node constraints "c<k>=v" (1-based stage k) fix a_kk = v - sum_{m<k} a_km.
#            Explicit-stage constraints "e<k>=v" (k >= 2) fix a_kk = 0 and c_k = v via a_k1 = v - sum_{1<m<k} a_km.
# Random starts: nodes uniform in [-0.2, 1.2] (sorted), rows rescaled to the nodes, diagonal U(0, 0.5),
# b ~ N(1/s, 0.4) (same scheme as search.py init 'c').  Success: residual 2-norm < 1e-11 and max|x| < 1e3;
# successes are appended to outprefix.sol (one x per line, after a # header).
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Random, Printf

const tabf = ARGS[1]; const s = parse(Int, ARGS[2]); spec = ARGS[3]; nstart = parse(Int, ARGS[4]); seed = parse(Int, ARGS[5])
tlim = parse(Float64, ARGS[6]); outp = ARGS[7]
const L = Int[]; const R = Int[]; const G = Float64[]
for l in eachline(tabf)
    w = split(l); push!(L, parse(Int, w[1]) + 1); push!(R, parse(Int, w[2]) + 1); push!(G, parse(Float64, w[3]))
end
const nt = length(L); const nA = s * (s + 1) ÷ 2; const nx = nA + s
aidx(i, j) = i * (i - 1) ÷ 2 + j          # 1-based (i, j) -> 1-based index in x
const fixv = Dict{Int,Float64}(); const cfix = Dict{Int,Float64}(); const efix = Dict{Int,Float64}()
if spec != "-"
    for t in split(spec, ",")
        k, v = split(t, "=")
        val = occursin("/", v) ? (a = split(v, "/"); parse(Float64, a[1]) / parse(Float64, a[2])) : parse(Float64, v)
        if startswith(k, "c")
            cfix[parse(Int, k[2:end])] = val
        elseif startswith(k, "e")
            efix[parse(Int, k[2:end])] = val
        else
            fixv[parse(Int, k) + 1] = val
        end
    end
end
det = Set(keys(fixv)); for k in keys(cfix); push!(det, aidx(k, k)); end
for k in keys(efix); push!(det, aidx(k, k)); push!(det, aidx(k, 1)); end
const free = [m for m in 1:nx if !(m in det)]; const nz = length(free)

const P = zeros(nt, s); const dP = zeros(nt, s, nA); const g = zeros(s); const dg = zeros(s, nA); const A = zeros(s, s)
const xbuf = zeros(nx); const Jx = zeros(nt, nx); const rx = zeros(nt)
function buildx!(x, z)
    x[free] .= z
    for (m, v) in fixv; x[m] = v; end
    for (k, v) in cfix
        acc = v; for m in 1:k-1; acc -= x[aidx(k, m)]; end; x[aidx(k, k)] = acc
    end
    for (k, v) in efix
        x[aidx(k, k)] = 0.0
        acc = v; for m in 2:k-1; acc -= x[aidx(k, m)]; end; x[aidx(k, 1)] = acc
    end
    x
end
function resjac!(r, J, x, want)
    for i in 1:s, j in 1:i; A[i, j] = x[aidx(i, j)]; end
    P[1, :] .= 1.0
    want && (dP[1, :, :] .= 0.0)
    @inbounds for k in 2:nt
        l = L[k]; rr = R[k]
        for i in 1:s
            acc = 0.0; for j in 1:i; acc += A[i, j] * P[rr, j]; end; g[i] = acc
        end
        if want
            for i in 1:s
                ni = i * (i + 1) ÷ 2
                for mm in 1:ni
                    acc = 0.0; for j in 1:i; acc += A[i, j] * dP[rr, j, mm]; end; dg[i, mm] = acc
                end
                base = i * (i - 1) ÷ 2
                for j in 1:i; dg[i, base + j] += P[rr, j]; end
                for mm in 1:ni; dP[k, i, mm] = dP[l, i, mm] * g[i] + P[l, i] * dg[i, mm]; end
                for mm in ni+1:nA; dP[k, i, mm] = 0.0; end
            end
        end
        for i in 1:s; P[k, i] = P[l, i] * g[i]; end
    end
    @inbounds for k in 1:nt
        acc = 0.0; for i in 1:s; acc += x[nA + i] * P[k, i]; end
        r[k] = G[k] * acc - 1.0
        if want
            for mm in 1:nA
                acc = 0.0; for i in 1:s; acc += x[nA + i] * dP[k, i, mm]; end; J[k, mm] = G[k] * acc
            end
            for i in 1:s; J[k, nA + i] = G[k] * P[k, i]; end
        end
    end
end
# chain rule for node constraints: a_kk = v - sum a_km  =>  d/da_km += -d/da_kk
function f!(r, z, _)
    buildx!(xbuf, z); resjac!(r, Jx, xbuf, false); r
end
function j!(J, z, _)
    buildx!(xbuf, z); resjac!(rx, Jx, xbuf, true)
    for (k, _) in cfix, m in 1:k-1
        @views Jx[:, aidx(k, m)] .-= Jx[:, aidx(k, k)]
    end
    for (k, _) in efix, m in 2:k-1
        @views Jx[:, aidx(k, m)] .-= Jx[:, aidx(k, 1)]
    end
    @inbounds for (q, m) in enumerate(free), k in 1:nt; J[k, q] = Jx[k, m]; end
    J
end
function start(rng)
    c = sort(rand(rng, s) .* 1.4 .- 0.2); Am = zeros(s, s)
    for i in 1:s
        Am[i, i] = 0.5 * rand(rng)
        for j in 1:i-1; Am[i, j] = randn(rng); end
        off = sum(Am[i, 1:i-1])
        if i > 1 && abs(off) > 1e-3; Am[i, 1:i-1] .*= (c[i] - Am[i, i]) / off; end
    end
    b = 1 / s .+ 0.4 .* randn(rng, s)
    x = vcat([Am[i, j] for i in 1:s for j in 1:i], b)
    x[free]
end
const alg = LevenbergMarquardt()
rng = MersenneTwister(seed)
function solve1(z0)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nt)), z0)
    sol = solve(prob, alg; maxiters = 3000, abstol = 1e-15, reltol = 1e-15)
    x = buildx!(zeros(nx), sol.u); r = zeros(nt); resjac!(r, Jx, x, false)
    x, norm(r), sol.stats.nf
end
solve1(start(MersenneTwister(12345)))   # compile
t0 = time(); nsucc = 0; best = Inf; st = 0; nf = 0
open(outp * ".sol", "a") do fo
    global nsucc, best, st, nf
    while st < nstart && time() - t0 < tlim
        x, res, n = solve1(start(rng)); nf += n
        if res < best
            best = res
            open(outp * ".best", "w") do fb
                @printf(fb, "# best so far: start %d res %.3e max|x| %.3g\n", st, res, maximum(abs, x))
                println(fb, join([@sprintf("%.17g", v) for v in x], " "))
            end
        end
        if res < 1e-11 && maximum(abs, x) < 1e3
            nsucc += 1
            c = [sum(x[aidx(i, j)] for j in 1:i) for i in 1:s]
            @printf("start %d res %.2e a11=%.6g c_s=%.6g a_ss=%.3g min|b|=%.2g\n", st, res, x[1], c[end], x[nA], minimum(abs, x[nA+1:end]))
            flush(stdout)
            @printf(fo, "# ns_dirk s=%d spec=%s seed=%d start=%d res=%.3e\n", s, spec, seed, st, res)
            println(fo, join([@sprintf("%.17g", v) for v in x], " ")); flush(fo)
        end
        st += 1
    end
end
@printf("SUMMARY ns_dirk table=%s s=%d spec=%s seed=%d: %d/%d successes (res<1e-11), best res %.2e, %.1f s, %d f-evals\n",
        basename(tabf), s, spec, seed, nsucc, st, best, time() - t0, nf)
