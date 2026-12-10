# Random-start search for explicit RK methods of effective order p with s stages.
#
# Unknowns x = [A (strict lower part, row by row), b, beta on trees of order 2..p-1].
# Residuals, one per tree t with |t| <= p (scaled by gamma(t)):
#     gamma(t) * [ (alpha*beta)(t) - (beta*e)(t) ],   "a*b" = a applied first, then b,
# with alpha the elementary weights, e = 1/gamma, beta(one-vertex tree) = 0, beta on order-p trees = 0 (cancels).
# Tree tables come from export_trees.py (JSON).
#
# Usage: julia eosearch.jl trees.json s nstarts seed outprefix [scale(gamma|none)] [initscale] [maxiters]
# Output: outprefix.log (one line per start), outprefix.sol (successful x vectors, full precision).

using JSON, LinearAlgebra, ForwardDiff, NonlinearSolve, Random, Printf

struct TreeData
    p::Int
    nt::Int
    ord::Vector{Int}
    gam::Vector{Float64}
    children::Vector{Vector{Int}}
    # flattened cuts per tree
    cstart::Vector{Int}      # cuts of tree t: cstart[t]:cstart[t+1]-1
    cmult::Vector{Float64}
    ctrunk::Vector{Int}      # 0 = empty trunk
    fstart::Vector{Int}      # forest of cut k: fidx[fstart[k]:fstart[k+1]-1]
    fidx::Vector{Int}
    bidx::Vector{Int}        # bidx[t] = position of beta(t) in x (0 if beta(t) = 0)
end

function load_trees(fn, s)
    J = JSON.parsefile(fn)
    p = J["p"]; ord = Int.(J["order"]); nt = length(ord)
    gam = Float64.(J["gamma"]); ch = [Int.(c) for c in J["children"]]
    cstart = Int[1]; cmult = Float64[]; ctrunk = Int[]; fstart = Int[1]; fidx = Int[]
    for t in 1:nt
        for c in J["cuts"][t]
            push!(cmult, c[1]); push!(ctrunk, c[2])
            append!(fidx, Int.(c[3:end])); push!(fstart, length(fidx) + 1)
        end
        push!(cstart, length(cmult) + 1)
    end
    nab = s * (s - 1) ÷ 2 + s
    bidx = zeros(Int, nt); k = nab
    for t in 1:nt
        if 2 <= ord[t] <= p - 1
            k += 1; bidx[t] = k
        end
    end
    TreeData(p, nt, ord, gam, ch, cstart, cmult, ctrunk, fstart, fidx, bidx), k
end

function resid!(r, x::AbstractVector{T}, D::TreeData, s::Int, scale::Bool) where {T}
    A = zeros(T, s, s); k = 0
    for i in 2:s, j in 1:i-1
        k += 1; A[i, j] = x[k]
    end
    b = x[k+1:k+s]
    nt = D.nt
    Phi = ones(T, s, nt); APhi = zeros(T, s, nt)
    al = zeros(T, nt); be = zeros(T, nt)
    for t in 1:nt
        for c in D.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views mul!(APhi[:, t], A, Phi[:, t])
        al[t] = dot(b, view(Phi, :, t))
        be[t] = D.bidx[t] > 0 ? x[D.bidx[t]] : zero(T)
    end
    for t in 1:nt
        acc = zero(T)
        for kc in D.cstart[t]:D.cstart[t+1]-1
            tr = D.ctrunk[kc]; m = D.cmult[kc]
            pa = one(T); pb = one(T)
            for q in D.fstart[kc]:D.fstart[kc+1]-1
                u = D.fidx[q]; pa *= al[u]; pb *= be[u]
            end
            if tr == 0
                acc += m * (pa - pb)
            else
                acc += m * (pa * be[tr] - pb / D.gam[tr])
            end
        end
        r[t] = scale ? acc * D.gam[t] : acc
    end
    r
end

function main()
    fn = ARGS[1]; s = parse(Int, ARGS[2]); nstarts = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4])
    pre = ARGS[5]
    scale = length(ARGS) >= 6 ? ARGS[6] == "gamma" : true
    isc = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 1.0
    maxit = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 2000
    D, nx = load_trees(fn, s)
    nab = s * (s - 1) ÷ 2 + s
    f!(r, x, _) = resid!(r, x, D, s, scale)
    rr = zeros(D.nt)
    g! = (r, y) -> resid!(r, y, D, s, scale)
    cfg = ForwardDiff.JacobianConfig(g!, rr, zeros(nx))
    j!(Jm, x, _) = ForwardDiff.jacobian!(Jm, g!, rr, x, cfg)
    alg = LevenbergMarquardt()
    log = open(pre * ".log", "a"); solf = open(pre * ".sol", "a")
    println(log, "# p=$(D.p) s=$s ntrees=$(D.nt) nx=$nx seed=$seed scale=$scale initscale=$isc maxit=$maxit")
    flush(log)
    rng = MersenneTwister(seed)
    for k in 1:nstarts
        x0 = zeros(nx)
        x0[1:nab] .= isc .* randn(rng, nab)
        x0[nab+1:end] .= 0.01 .* randn(rng, nx - nab)
        t0 = time()
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(D.nt)), x0)
        sol = try
            solve(prob, alg; maxiters = maxit, abstol = 1e-15, reltol = 1e-15)
        catch err
            println(log, "start $k error $(typeof(err))"); flush(log); continue
        end
        x = sol.u
        r = zeros(D.nt); resid!(r, x, D, s, scale)
        mx = maximum(abs, r)
        okf = all(isfinite, x)
        ok = okf && mx < 1e-10
        mc = maximum(abs, x[1:nab]); mb = nx > nab ? maximum(abs, x[nab+1:end]) : 0.0
        @printf(log, "start %d ok %d res %.3e maxAb %.3e maxbeta %.3e steps %d time %.2f %s\n",
                k, ok, mx, mc, mb, sol.stats.nsteps, time() - t0, string(sol.retcode))
        flush(log)
        if ok
            println(solf, "# seed $seed start $k res $mx p $(D.p) s $s")
            println(solf, join([repr(v) for v in x], " "))
            flush(solf)
        end
    end
    close(log); close(solf)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
