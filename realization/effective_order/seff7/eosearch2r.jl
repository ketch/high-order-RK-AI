# Copy of ../eosearch2.jl (seff7, 2026-12-11) that allows L_n restricted to a family to be rank deficient.
# Variable-projection search for explicit RK methods of effective order p (beta eliminated).
#
# Unknowns z = [A (strict lower, row by row), b_2..b_s], b_1 = 1 - sum(b_2..b_s) (so alpha([]) = 1 exactly).
# For n = 2..p, with E(t) = (alpha*beta)(t) - (beta*e)(t) ("a*b" = a first):
#   E(t) = K_t + (L_n beta_{n-1})_t for |t| = n, where K_t = E(t) evaluated with beta_{n-1} = 0 and L_n is a
#   constant integer matrix (full column rank, count_conditions.py). With D_n = diag(gamma(t)):
#   beta_{n-1} = -(D_n L_n)^+ D_n K,  residual r_n = N_n' D_n K,  N_n an orthonormal basis of the left null
#   space of D_n L_n.  r = [r_2; ...; r_p] has T_p conditions (alpha([]) = 1 is built in); r = 0 iff the method
#   has effective order p.  Solutions are written in the layout of eosearch.jl (A, b, beta) for refine.jl.
#
# Usage: julia eosearch2.jl trees.json s nstarts seed outprefix [initscale] [maxiters] [full|d1|d1c3_K]
# With "d1": ansatz D(1) (b' A = b' (I - C)) and c_s = 1, b computed from A (seen in all methods found first).

include(joinpath(@__DIR__, "..", "eosearch.jl"))

struct Proj
    rows::Vector{Vector{Int}}     # trees of order n
    cols::Vector{Vector{Int}}     # trees of order n-1 carrying beta (n-1 >= 2)
    Pinv::Vector{Matrix{Float64}} # (D L)^+ D
    NT::Vector{Matrix{Float64}}   # N' D
end

function build_proj(D::TreeData)
    p = D.p
    rows = [findall(==(n), D.ord) for n in 1:p]
    cols = [n - 1 >= 2 ? findall(==(n - 1), D.ord) : Int[] for n in 1:p]
    Pinv = Matrix{Float64}[]; NT = Matrix{Float64}[]
    for n in 1:p
        R = rows[n]; C = cols[n]
        ci = Dict(t => k for (k, t) in enumerate(C))
        L = zeros(length(R), length(C))
        for (r, t) in enumerate(R), kc in D.cstart[t]:D.cstart[t+1]-1
            tr = D.ctrunk[kc]; m = D.cmult[kc]
            f = D.fidx[D.fstart[kc]:D.fstart[kc+1]-1]
            if tr != 0 && haskey(ci, tr) && length(f) == 1 && D.ord[f[1]] == 1
                L[r, ci[tr]] += m
            end
            if tr != 0 && D.ord[tr] == 1 && length(f) == 1 && haskey(ci, f[1])
                L[r, ci[f[1]]] -= m
            end
        end
        Dg = Diagonal(D.gam[R])
        DL = Dg * L
        if isempty(C)
            push!(Pinv, zeros(0, length(R))); push!(NT, Matrix(Dg))
        else
            F = svd(DL; full = true)
            rk = count(>(1e-10 * F.S[1]), F.S)
            # (seff7 copy) rank deficiency allowed: beta directions that do not enter the order-n rows are irrelevant
            push!(Pinv, pinv(DL) * Dg)
            push!(NT, Matrix(F.U[:, rk+1:end]') * Dg)
        end
    end
    Proj(rows, cols, Pinv, NT)
end

# E(t) for tree t with current al, be
@inline function Eval(D::TreeData, t, al, be, ::Type{T}) where {T}
    acc = zero(T)
    for kc in D.cstart[t]:D.cstart[t+1]-1
        tr = D.ctrunk[kc]; m = D.cmult[kc]
        pa = one(T); pb = one(T)
        for q in D.fstart[kc]:D.fstart[kc+1]-1
            u = D.fidx[q]; pa *= al[u]; pb *= be[u]
        end
        acc += tr == 0 ? m * (pa - pb) : m * (pa * be[tr] - pb / D.gam[tr])
    end
    acc
end

const D1MODE = Ref(false)   # ansatz D(1): b' A = b' (I - C), c_s = 1; then b is determined by A

function tableau_of(z::AbstractVector{T}, s) where {T}
    A = zeros(T, s, s); k = 0
    b = Vector{T}(undef, s)
    if !D1MODE[]
        for i in 2:s, j in 1:i-1
            k += 1; A[i, j] = z[k]
        end
        b[2:s] .= z[k+1:k+s-1]; b[1] = 1 - sum(b[2:s])
    else
        for i in 2:s, j in 1:i-1
            (i == s && j == 1) && continue
            k += 1; A[i, j] = z[k]
        end
        A[s, 1] = 1 - sum(A[s, 2:s-1])          # c_s = 1
        c = vec(sum(A, dims = 2))
        b[s] = one(T)
        for j in s-1:-1:1                          # b' (A + C - I) = 0, back substitution
            acc = zero(T)
            for i in j+1:s
                acc += b[i] * A[i, j]
            end
            b[j] = -acc / (c[j] - 1)
        end
        b ./= sum(b)
    end
    A, b
end

function alpha_of(z::AbstractVector{T}, D::TreeData, s) where {T}
    A, b = tableau_of(z, s)
    Phi = ones(T, s, D.nt); APhi = zeros(T, s, D.nt); al = zeros(T, D.nt)
    for t in 1:D.nt
        for c in D.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views mul!(APhi[:, t], A, Phi[:, t])
        al[t] = dot(b, view(Phi, :, t))  # NOTE: dot conjugates b; correct for real input only (NOTES.md Section 2)
    end
    A, b, al
end

function vp_resid!(r, z::AbstractVector{T}, D::TreeData, P::Proj, s; betaout = nothing) where {T}
    _, _, al = alpha_of(z, D, s)
    be = zeros(T, D.nt)
    off = 0
    for n in 2:D.p
        R = P.rows[n]
        K = [Eval(D, t, al, be, T) for t in R]
        if !isempty(P.cols[n])
            bn = -(P.Pinv[n] * K)
            for (k, t) in enumerate(P.cols[n])
                be[t] = bn[k]
            end
        end
        rn = P.NT[n] * K
        r[off+1:off+length(rn)] .= rn; off += length(rn)
    end
    betaout === nothing || (betaout .= be)
    r
end

function main2()
    fn = ARGS[1]; s = parse(Int, ARGS[2]); nstarts = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4])
    pre = ARGS[5]
    isc = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1.0
    maxit = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 3000
    mode = length(ARGS) >= 8 ? ARGS[8] : "full"
    D1MODE[] = mode == "d1" || startswith(mode, "d1c3_")
    # "d1c3_K": D(1) plus the structure seen in the (8,10) methods, as extra residuals:
    # b_2..b_K = 0, and for stages i > K: (Ac - c^2/2)_i = 0, (Ac^2 - c^3/3)_i = 0, (A q)_i = 0 with q = Ac - c^2/2.
    KS = startswith(mode, "d1c3_") ? parse(Int, mode[6:end]) : 0
    D, nxfull = load_trees(fn, s)
    P = build_proj(D)
    nz = D1MODE[] ? s * (s - 1) ÷ 2 - 1 : s * (s - 1) ÷ 2 + s - 1
    nr0 = sum(size(P.NT[n], 1) for n in 2:D.p)
    nst = KS > 0 ? (KS - 1) + 3 * (s - KS) : 0
    nr = nr0 + nst
    function g!(r, y)
        vp_resid!(view(r, 1:nr0), y, D, P, s)
        if KS > 0
            A, b = tableau_of(y, s)
            c = vec(sum(A, dims = 2)); q = A * c .- c .^ 2 ./ 2; c3 = A * (c .^ 2) .- c .^ 3 ./ 3; Aq = A * q
            k = nr0
            for i in 2:KS
                k += 1; r[k] = b[i]
            end
            for i in KS+1:s
                r[k+1] = q[i]; r[k+2] = c3[i]; r[k+3] = Aq[i]; k += 3
            end
        end
        r
    end
    rr = zeros(nr)
    cfg = ForwardDiff.JacobianConfig(g!, rr, zeros(nz))
    f!(r, z, _) = g!(r, z)
    j!(Jm, z, _) = ForwardDiff.jacobian!(Jm, g!, rr, z, cfg)
    alg = LevenbergMarquardt()
    log = open(pre * ".log", "a"); solf = open(pre * ".sol", "a")
    println(log, "# VP p=$(D.p) s=$s ntrees=$(D.nt) nz=$nz nres=$nr seed=$seed initscale=$isc maxit=$maxit mode=$mode")
    flush(log)
    rng = MersenneTwister(seed)
    for k in 1:nstarts
        z0 = isc .* randn(rng, nz)
        t0 = time()
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nr)), z0)
        sol = try
            solve(prob, alg; maxiters = maxit, abstol = 1e-15, reltol = 1e-15)
        catch err
            println(log, "start $k error $(typeof(err))"); flush(log); continue
        end
        z = sol.u
        # full residual in the eosearch.jl layout
        A, b, al = alpha_of(z, D, s)
        be = zeros(D.nt); r = zeros(nr0)
        okf = all(isfinite, z)
        okf && vp_resid!(r, z, D, P, s; betaout = be)
        x = zeros(nxfull); q = 0
        for i in 2:s, j in 1:i-1
            q += 1; x[q] = A[i, j]
        end
        x[q+1:q+s] .= b
        for t in 1:D.nt
            D.bidx[t] > 0 && (x[D.bidx[t]] = be[t])
        end
        rf = zeros(D.nt)
        okf && resid!(rf, x, D, s, true)
        mx = okf ? maximum(abs, rf) : Inf
        ok = okf && mx < 1e-10
        mc = maximum(abs, x[1:q+s]); mb = maximum(abs, be)
        @printf(log, "start %d ok %d res %.3e maxAb %.3e maxbeta %.3e steps %d time %.2f %s vpres %.3e\n",
                k, ok, mx, mc, mb, sol.stats.nsteps, time() - t0, string(sol.retcode), okf ? maximum(abs, r) : Inf)
        flush(log)
        if ok
            println(solf, "# VP seed $seed start $k res $mx p $(D.p) s $s")
            println(solf, join([repr(v) for v in x], " "))
            flush(solf)
        end
    end
    close(log); close(solf)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main2()
end
