# Checker B (seff7): joint (A, b, beta) LM search for effective order, tables from export_tables.py (own code).
# Usage: julia eobj.jl tables.json c2 nstarts seed outprefix [initscale] [maxiters]
#   c2: "free" or a number (a_21 fixed). Unknowns: free A entries (row by row), b (all s), beta on the family
#   trees of orders 2..p-1 (beta(.) = 0, beta on order-p trees cancels). Residual of row t:
#   gamma(t) * ((alpha*beta)(t) - (beta*e)(t)), all admissible cuts with multiplicities.
using JSON, LinearAlgebra, ForwardDiff, NonlinearSolve, Random, Printf

struct Tab
    s::Int; p::Int; nt::Int
    children::Vector{Vector{Int}}
    einv::Vector{Float64}
    btrees::Vector{Int}
    rg::Vector{Float64}                 # gamma of each equation row
    tm::Vector{Vector{Tuple{Float64, Vector{Int}, Int}}}   # terms per row
end

function load(fn)
    D = JSON.parsefile(fn)
    ch = [Vector{Int}(c) for c in D["children"]]
    einv = [1.0 / g for g in D["gam"]]
    rows = D["rows"]
    tm = [[(Float64(t[1]), Vector{Int}(t[2]), Int(t[3])) for t in r["terms"]] for r in rows]
    Tab(D["s"], D["p"], D["nt"], ch, einv, Vector{Int}(D["btrees"]), [Float64(r["gam"]) for r in rows], tm)
end

const PC = get(ENV, "EOBJ_PC", "0") == "1"
# PC mode (only with c2 fixed): "partial chart" unknowns, row i: c_i in place of a_i1, at_i2 = c2 * a_i2 in place of
# a_i2, a_ij (j >= 3); then B = b_1 + b_2, bt_2 = c2 * b_2, b_3..b_s. Same equations, rescaled unknowns, so that
# small c2 (stage 2 close to a derivative stage) does not need unknowns of size 1/c2.
function unpack(z::AbstractVector{T}, Tb, fixc2) where {T}
    s = Tb.s
    if PC
        fixc2 === nothing && error("EOBJ_PC=1 needs a fixed c2")
        A = zeros(T, s, s); k = 0; cc = zeros(T, s)
        A[2, 1] = fixc2
        for i in 3:s
            k += 1; cc[i] = z[k]
            k += 1; A[i, 2] = z[k] / fixc2
            for j in 3:i-1
                k += 1; A[i, j] = z[k]
            end
            A[i, 1] = cc[i] - sum(A[i, j] for j in 2:i-1)
        end
        b = Vector{T}(undef, s)
        b[2] = z[k+2] / fixc2; b[1] = z[k+1] - b[2]
        for i in 3:s
            b[i] = z[k+i]
        end
        return A, b, k + s
    end
    A = zeros(T, s, s); k = 0
    for i in 2:s, j in 1:i-1
        if i == 2 && j == 1 && fixc2 !== nothing
            A[i, j] = fixc2
        else
            k += 1; A[i, j] = z[k]
        end
    end
    b = z[k+1:k+s]
    A, b, k + s
end

function resid!(r, z::AbstractVector{T}, Tb, fixc2) where {T}
    s = Tb.s; nt = Tb.nt
    A, b, nAb = unpack(z, Tb, fixc2)
    Phi = ones(T, s, nt); APhi = zeros(T, s, nt); al = zeros(T, nt)
    for t in 1:nt
        for c in Tb.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views APhi[:, t] .= A * Phi[:, t]
        al[t] = sum(b[i] * Phi[i, t] for i in 1:s)      # bilinear, no conjugation
    end
    be = zeros(T, nt)
    for (k, t) in enumerate(Tb.btrees)
        be[t] = z[nAb+k]
    end
    for (ri, terms) in enumerate(Tb.tm)
        acc = zero(T)
        for (m, F, tr) in terms
            pa = one(T); pb = one(T)
            for u in F
                pa *= al[u]; pb *= be[u]
            end
            acc += tr == 0 ? m * (pa - pb) : m * (pa * be[tr] - pb * Tb.einv[tr])
        end
        r[ri] = Tb.rg[ri] * acc
    end
    r
end

function main()
    Tb = load(ARGS[1])
    fixc2 = ARGS[2] == "free" ? nothing : parse(Float64, ARGS[2])
    nstarts = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4]); pre = ARGS[5]
    isc = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1.0
    maxit = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 3000
    s = Tb.s
    nAb = s * (s - 1) ÷ 2 + s - (fixc2 === nothing ? 0 : 1)
    nz = nAb + length(Tb.btrees); nr = length(Tb.tm)
    g!(r, z) = resid!(r, z, Tb, fixc2)
    rr = zeros(nr)
    cfg = ForwardDiff.JacobianConfig(g!, rr, zeros(nz))
    f!(r, z, _) = g!(r, z)
    j!(Jm, z, _) = ForwardDiff.jacobian!(Jm, g!, rr, z, cfg)
    log = open(pre * ".log", "a"); solf = open(pre * ".sol", "a")
    println(log, "# eobj joint LM PC=$PC s=$s p=$(Tb.p) tables=$(ARGS[1]) c2=$(ARGS[2]) nz=$nz nres=$nr seed=$seed initscale=$isc maxit=$maxit")
    flush(log)
    rng = MersenneTwister(seed)
    bestres = Inf
    for k in 1:nstarts
        z0 = zeros(nz); z0[1:nAb] .= isc .* randn(rng, nAb)
        t0 = time()
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nr)), z0)
        sol = try
            solve(prob, LevenbergMarquardt(); maxiters = maxit, abstol = 1e-15, reltol = 1e-15)
        catch err
            println(log, "start $k error $(typeof(err))"); flush(log); continue
        end
        z = sol.u
        r = zeros(nr)
        okf = all(isfinite, z)
        okf && g!(r, z)
        mx = okf && all(isfinite, r) ? maximum(abs, r) : Inf
        A, b, _ = unpack(z, Tb, fixc2)
        c = vec(sum(A, dims = 2))
        gap = minimum(abs(c[i] - c[j]) for i in 2:s for j in 1:i-1)
        mAb = max(maximum(abs, A), maximum(abs, b))
        mbe = isempty(Tb.btrees) ? 0.0 : maximum(abs, z[nAb+1:end])
        @printf(log, "start %d ok %d res %.3e res2 %.3e c2 %.4e maxAb %.3e maxbeta %.3e gap %.2e steps %d time %.2f %s\n",
                k, mx < 1e-10, mx, okf ? norm(r) : Inf, c[2], mAb, mbe, gap, sol.stats.nsteps, time() - t0, string(sol.retcode))
        flush(log)
        line = join([repr(v) for v in vcat([A[i, j] for i in 2:s for j in 1:i-1], b, z[nAb+1:end])], " ")
        if mx < 1e-10
            println(solf, "# start $k res $mx (A strict lower row by row, b, beta on btrees)"); println(solf, line); flush(solf)
        end
        if mx < bestres
            bestres = mx
            open(pre * ".best", "w") do io
                println(io, "# start $k res $mx (A strict lower row by row, b, beta on btrees)"); println(io, line)
            end
        end
    end
    close(log); close(solf)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
