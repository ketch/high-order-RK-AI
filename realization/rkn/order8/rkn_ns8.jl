# Random-start search for explicit RKN methods with NonlinearSolve.jl LevenbergMarquardt (geodesic acceleration,
# the project's default solver), analytic forward-mode Jacobian over the tree recursion.
# Copy of ../rkn_ns.jl with the extra mode B0 (b = d(I-C)).
# Usage: julia rkn_ns8.jl progfile p s nstarts timelimit seed tag outdir [cfix]
#   progfile from rkn_prog.py; successes (max |residual| < 1e-11) written as outdir/raw_s{s}_p{p}_{tag}_{seed}_{k}.txt
#   (same raw format as search_rkn.py, unknown order: A strictly lower row by row, c, d, b)
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Random, Printf, ForwardDiff

const progfile = ARGS[1]; const p = parse(Int, ARGS[2]); const s = parse(Int, ARGS[3])
const nstarts = parse(Int, ARGS[4]); const tlim = parse(Float64, ARGS[5]); const seed = parse(Int, ARGS[6])
const tag = ARGS[7]; const outdir = ARGS[8]
const mode = length(ARGS) >= 9 ? ARGS[9] : "none"   # extra (structure) equations, see extras()
const lines = readlines(progfile)
const nt = parse(Int, split(lines[1])[1]); const nc = parse(Int, split(lines[1])[2])
const K = Int[]; const KIDS = Vector{Vector{Int}}(); const DR = Float64[]; const BF = Bool[]; const BR = Float64[]
for l in lines[2:end]
    f = split(l); k = parse(Int, f[1]); m = parse(Int, f[2])
    push!(K, k); push!(KIDS, parse.(Int, f[3:2+m])); push!(DR, parse(Float64, f[4+m])); push!(BF, f[5+m] == "1"); push!(BR, parse(Float64, f[6+m]))
end
const NA = s*(s-1)÷2; const P = NA + 3s
const Aidx = zeros(Int, s, s); let q = 0; for i in 1:s, j in 1:i-1; q += 1; Aidx[i, j] = q; end; end
ic(i) = NA + i; id(i) = NA + s + i; ib(i) = NA + 2s + i
# Structure equations for the equality cases of NOTES.md Section 3.5 (soft: added to the residual vector).
#  S0: c_1 = 0, A1 = c^2/2.            S1: (Ac)_i = c_i^3/6, (Ac^2)_i = c_i^4/12 for i >= 3.
#  E0: c_n = 1, b_n = 0, b = d(I-C), dA = d(I-C)^2/2.   E1: (dCA)_j = (d p_1(C))_j, (dC^2A)_j = (d p_2(C))_j, j <= n-2.
function extras(x::AbstractVector{T}) where T
    A = zeros(T, s, s); for i in 1:s, j in 1:i-1; A[i, j] = x[Aidx[i, j]]; end
    c = x[NA+1:NA+s]; d = x[NA+s+1:NA+2s]; b = x[NA+2s+1:NA+3s]
    e = T[]
    if occursin("S0", mode); push!(e, c[1]); append!(e, A * ones(T, s) .- c .^ 2 ./ 2); end
    if occursin("S1", mode); r1 = A * c .- c .^ 3 ./ 6; r2 = A * (c .^ 2) .- c .^ 4 ./ 12; append!(e, r1[3:s]); append!(e, r2[3:s]); end
    if occursin("E0", mode)
        push!(e, c[s] - 1); push!(e, b[s]); append!(e, b .- d .* (1 .- c)); append!(e, (A' * d) .- d .* (1 .- c) .^ 2 ./ 2)
    end
    if occursin("B0", mode); append!(e, b .- d .* (1 .- c)); end      # bbar = b(1-c) (Lemma 6 analog)
    for m in eachmatch(r"R(\d)(\d)", mode)        # repeated node c_i = c_j
        i, j = parse(Int, m.captures[1]), parse(Int, m.captures[2]); push!(e, c[i] - c[j])
    end
    if occursin("E1", mode)
        p1(t) = ((1 - t) - (1 - t^3) / 3) / 2; p2(t) = ((1 - t) - (1 - t^4) / 4) / 3
        r1 = A' * (d .* c) .- d .* p1.(c); r2 = A' * (d .* c .^ 2) .- d .* p2.(c)
        append!(e, r1[1:s-2]); append!(e, r2[1:s-2])
    end
    e
end
const nex = length(extras(zeros(P)))
const nres = max(nc + nex, P)
const V = zeros(s, nt); const DV = zeros(s, P, nt); const Au = zeros(s); const DAu = zeros(s, P)

function evalall!(x, wantJ)
    for t in 1:nt
        k = K[t]
        @inbounds for i in 1:s
            ci = x[ic(i)]
            V[i, t] = k == 0 ? 1.0 : ci^k
        end
        if wantJ
            fill!(view(DV, :, :, t), 0.0)
            if k > 0
                @inbounds for i in 1:s
                    DV[i, ic(i), t] = k * x[ic(i)]^(k-1)
                end
            end
        end
        for u in KIDS[t]
            # Au = A * V[:,u]
            @inbounds for i in 1:s
                acc = 0.0
                for j in 1:i-1
                    acc += x[Aidx[i, j]] * V[j, u]
                end
                Au[i] = acc
            end
            if wantJ
                fill!(DAu, 0.0)
                @inbounds for i in 1:s, j in 1:i-1
                    a = x[Aidx[i, j]]
                    for q in 1:P
                        DAu[i, q] += a * DV[j, q, u]
                    end
                    DAu[i, Aidx[i, j]] += V[j, u]
                end
                @inbounds for i in 1:s, q in 1:P
                    DV[i, q, t] = V[i, t] * DAu[i, q] + Au[i] * DV[i, q, t]
                end
            end
            @inbounds for i in 1:s
                V[i, t] *= Au[i]
            end
        end
    end
end

function res!(r, x, _)
    evalall!(x, false)
    fill!(r, 0.0); m = 0
    for t in 1:nt
        m += 1; acc = 0.0
        for i in 1:s; acc += x[id(i)] * V[i, t]; end
        r[m] = (acc - DR[t]) / DR[t]
        if BF[t]
            m += 1; acc = 0.0
            for i in 1:s; acc += x[ib(i)] * V[i, t]; end
            r[m] = (acc - BR[t]) / BR[t]
        end
    end
    if nex > 0
        r[nc+1:nc+nex] .= extras(x)
    end
    r
end

function jac!(J, x, _)
    evalall!(x, true)
    fill!(J, 0.0); m = 0
    for t in 1:nt
        m += 1
        @inbounds for q in 1:P
            acc = 0.0
            for i in 1:s; acc += x[id(i)] * DV[i, q, t]; end
            J[m, q] = acc / DR[t]
        end
        @inbounds for i in 1:s; J[m, id(i)] += V[i, t] / DR[t]; end
        if BF[t]
            m += 1
            @inbounds for q in 1:P
                acc = 0.0
                for i in 1:s; acc += x[ib(i)] * DV[i, q, t]; end
                J[m, q] = acc / BR[t]
            end
            @inbounds for i in 1:s; J[m, ib(i)] += V[i, t] / BR[t]; end
        end
    end
    if nex > 0
        J[nc+1:nc+nex, :] .= ForwardDiff.jacobian(extras, x)
    end
    J
end

# Jacobian self-check
let x = randn(MersenneTwister(1), P) .* 0.5, J = zeros(nres, P), r1 = zeros(nres), r2 = zeros(nres)
    jac!(J, x, nothing); h = 1e-6; err = 0.0
    for q in 1:P
        xp = copy(x); xp[q] += h; xm = copy(x); xm[q] -= h
        res!(r1, xp, nothing); res!(r2, xm, nothing)
        err = max(err, maximum(abs.((r1 .- r2) ./ (2h) .- J[:, q])))
    end
    println("p=$p s=$s tag=$tag mode=$mode unknowns=$P conditions=$nc extra=$nex  jacobian check max error $err"); flush(stdout)
end

mkpath(outdir)
rng = MersenneTwister(seed)
alg = LevenbergMarquardt()
t0 = time(); nsucc = 0; nst = 0; best = Inf
for k in 0:nstarts-1
    global nsucc, nst, best
    time() - t0 > tlim && break
    x0 = randn(rng, P) .* 0.5
    for i in 1:s; x0[ic(i)] = rand(rng); end
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(res!; jac = jac!, resid_prototype = zeros(nres)), x0)
    sol = try
        solve(prob, alg; maxiters = 3000, abstol = 1e-14, reltol = 1e-14)
    catch e
        println("start $k error $e"); continue
    end
    nst += 1
    r = zeros(nres); res!(r, sol.u, nothing); mx = maximum(abs, r); best = min(best, mx)
    if 1e-11 <= mx < 1e-8
        @printf("NEAR start %d maxres %.2e max|x| %.3g c=%s\n", k, mx, maximum(abs, sol.u), string(round.(sol.u[NA+1:NA+s], digits = 6)))
    end
    if mx < 1e-11
        nsucc += 1
        c = sol.u[NA+1:NA+s]
        @printf("SUCCESS start %d maxres %.2e max|x| %.3g c=%s\n", k, mx, maximum(abs, sol.u), string(round.(c, digits = 6)))
        open(joinpath(outdir, "raw_s$(s)_p$(p)_$(tag)$(mode == "none" ? "" : mode)_$(seed)_$(k).txt"), "w") do f
            @printf(f, "# raw double solution p=%d s=%d %s seed=%d start=%d res=%.3e mode=%s\n", p, s, tag, seed, k, norm(r), mode)
            println(f, join([repr(v) for v in sol.u], " "))
        end
    end
    if k % 200 == 0
        @printf("start %d t=%.0fs succ=%d last maxres=%.2e best=%.2e\n", k, time() - t0, nsucc, mx, best)
    end
    flush(stdout)
end
@printf("DONE starts=%d successes=%d time=%.0fs best maxres=%.2e\n", nst, nsucc, time() - t0, best)
