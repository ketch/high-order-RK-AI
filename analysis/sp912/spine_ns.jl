# NonlinearSolve LevenbergMarquardt (geodesic acceleration, defaults) on the spine system Sp(p,s),
# reduced unknowns as in spinejit.py:
#   x = [c_2..c_s, a_ij (2<=j<i<=s, row by row), b_2..b_s];  residual r_w = ((n+m)!/z) b.v_w - 1.
# usage: julia spine_ns.jl p s starts.bin k0 k1 [n=0] [fixcs=0] [c2fix=0] [alg=lm|lmnogeo] [iters=4000] [outdir=.]
# starts.bin from gen_starts.py (row k = start k, 0-based, file holds starts k0file..);
# here k indexes rows of the file (0-based).
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve

function words(p)
    par = [0]; op = [-1]; L = [0]; z = [1]; frontier = [1]
    for len in 1:p-2
        nf = Int[]
        for k in frontier, o in (0, 1)
            push!(par, k); push!(op, o); push!(L, len); push!(z, z[k] * (o == 1 ? len + 1 : 1))
            push!(nf, length(par))
        end
        frontier = nf
    end
    par, op, L, z
end

struct SpineSys
    s::Int; p::Int; n::Int
    par::Vector{Int}; op::Vector{Int}; wt::Vector{Float64}
    V::Matrix{Float64}; dV::Array{Float64,3}; c::Vector{Float64}; A::Matrix{Float64}; b::Vector{Float64}
end
function SpineSys(s, p, n)
    par, op, L, z = words(p)
    wt = [Float64(factorial(big(n + L[k] + 2))) / z[k] for k in eachindex(par)]
    nw = length(par); nca = (s - 1) + (s - 1) * (s - 2) ÷ 2
    SpineSys(s, p, n, par, op, wt, zeros(s, nw), zeros(nca, s, nw), zeros(s), zeros(s, s), zeros(s))
end
nx(S::SpineSys) = (S.s - 1) * (S.s + 2) ÷ 2

function resjac!(r, J, S::SpineSys, x, wantJ::Bool)
    s = S.s; c = S.c; A = S.A; b = S.b; V = S.V; dV = S.dV
    q = 0; c[1] = 0.0
    @inbounds for i in 2:s; q += 1; c[i] = x[q]; end
    fill!(A, 0.0)
    @inbounds for i in 3:s, j in 2:i-1; q += 1; A[i, j] = x[q]; end
    b[1] = 0.0
    @inbounds for i in 2:s; q += 1; b[i] = x[q]; end
    nc = s - 1; nca = nc + (s - 1) * (s - 2) ÷ 2; nw = length(S.par)
    @inbounds for i in 1:s
        V[i, 1] = c[i]
        if wantJ
            for qq in 1:nca; dV[qq, i, 1] = 0.0; end
            i >= 2 && (dV[i-1, i, 1] = 1.0)
        end
    end
    @inbounds for w in 2:nw
        pw = S.par[w]
        if S.op[w] == 0
            for i in 1:s
                acc = 0.0
                for j in 2:i-1; acc += A[i, j] * V[j, pw]; end
                V[i, w] = acc
                if wantJ
                    for qq in 1:nca; dV[qq, i, w] = 0.0; end
                    base = nc + (i - 3) * (i - 2) ÷ 2
                    for j in 2:i-1
                        a = A[i, j]
                        @simd for qq in 1:nca; dV[qq, i, w] += a * dV[qq, j, pw]; end
                        dV[base + j - 1, i, w] += V[j, pw]
                    end
                end
            end
        else
            for i in 1:s
                V[i, w] = c[i] * V[i, pw]
                if wantJ
                    @simd for qq in 1:nca; dV[qq, i, w] = c[i] * dV[qq, i, pw]; end
                    i >= 2 && (dV[i-1, i, w] += V[i, pw])
                end
            end
        end
    end
    @inbounds for w in 1:nw
        acc = 0.0
        for i in 2:s; acc += b[i] * V[i, w]; end
        r[w] = S.wt[w] * acc - 1.0
        if wantJ
            for qq in 1:nca
                t = 0.0
                for i in 2:s; t += b[i] * dV[qq, i, w]; end
                J[w, qq] = S.wt[w] * t
            end
            for i in 2:s; J[w, nca + i - 1] = S.wt[w] * V[i, w]; end
        end
    end
    r
end

function main()
    p, s = parse(Int, ARGS[1]), parse(Int, ARGS[2]); file = ARGS[3]
    k0, k1 = parse(Int, ARGS[4]), parse(Int, ARGS[5])
    opt = Dict(split(a, "=")[1] => split(a, "=")[2] for a in ARGS[6:end])
    n = parse(Int, get(opt, "n", "0")); fixcs = parse(Int, get(opt, "fixcs", "0"))
    alg = get(opt, "alg", "lm"); iters = parse(Int, get(opt, "iters", "4000"))
    outdir = get(opt, "outdir", "."); tag = get(opt, "tag", "ns$(alg)_p$(p)_s$(s)_n$(n)_f$(fixcs)_c2f$(get(opt, "c2fix", "0"))")
    S = SpineSys(s, p, n); N = nx(S); nw = length(S.par)
    X = reinterpret(Float64, read(file)); X = reshape(collect(X), N, :)
    c2fix = parse(Int, get(opt, "c2fix", "0"))   # 1: keep c_2 at its start value (set by gen_starts.py c2=...)
    free = trues(N); fixcs == 1 && (free[s-1] = false); c2fix == 1 && (free[1] = false)
    c2val = Ref(0.0)
    full(y) = (x = zeros(N); x[free] .= y; fixcs == 1 && (x[s-1] = 1.0); c2fix == 1 && (x[1] = c2val[]); x)
    Jbuf = zeros(nw, N); rbuf = zeros(nw)
    f!(r, y, _) = (resjac!(r, Jbuf, S, full(y), false); r)
    j!(Jo, y, _) = (resjac!(rbuf, Jbuf, S, full(y), true); Jo .= Jbuf[:, free]; Jo)
    A = alg == "lm" ? LevenbergMarquardt() : LevenbergMarquardt(; disable_geodesic = Val(true))
    for k in k0:k1-1
        y0 = X[free, k+1]; c2val[] = X[1, k+1]
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nw)), y0)
        t0 = time()
        sol = solve(prob, A; maxiters = iters, abstol = 1e-15, reltol = 1e-15)
        dt = time() - t0
        x = full(sol.u); r = resjac!(zeros(nw), Jbuf, S, x, false)
        mr = all(isfinite, r) ? maximum(abs, r) : Inf
        # full-tableau coefficient size: a_i1 = c_i - sum_j a_ij, b_1 = 1 - sum b
        Af = copy(S.A); Af[:, 1] .= S.c .- vec(sum(S.A, dims = 2)); bf = copy(S.b); bf[1] = 1 - sum(S.b)
        mc = all(isfinite, x) ? max(maximum(abs, Af), maximum(abs, bf)) : Inf
        ok = Int(mr < 1e-10)
        println("$tag $p $s $k $ok $(round(mr, sigdigits=4)) $(round(mc, sigdigits=4)) $(round(S.c[end], digits=6)) $(round(S.c[2], sigdigits=4)) $(sol.stats.nsteps) $(round(dt, digits=2)) $(sol.retcode)")
        flush(stdout)
        if ok == 1
            open(joinpath(outdir, "sol_$(tag)_k$(k).bin"), "w") do io; write(io, x); end
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__; main(); end
