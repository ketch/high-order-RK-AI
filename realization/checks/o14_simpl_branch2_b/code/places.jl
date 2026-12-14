# Places of the normalization of C above one opening base (an irreducible L(k), or k = oo), exact.
# usage: julia places.jl remaining.json BASE MODE P
#   BASE: "inf" or a polynomial in k, e.g. "6*k^2-15*k+10";  MODE: "all" or "target";  P: series precision
include("common.jl")
include("puiseux.jl")

C, v, _ = load_regular(ARGS[1])
BASE = ARGS[2]; MODE = ARGS[3]; P0 = parse(Int, ARGS[4])
mcof = cofactors(W)
RA, avars, dsc = sextic_disc()

# dense arrays over Q: A[i+1, j+1] = coeff of k^i x^j, with optional reversal (homogenization) in k and/or x
function dense(p, dk, dx; revk = false, revx = false)
    A = [zero(QQ) for _ in 0:dk, _ in 0:dx]
    for (c, e) in zip(coefficients(p), exponent_vectors(p))
        i = revk ? dk - e[1] : e[1]
        j = revx ? dx - e[2] : e[2]
        A[i+1, j+1] += c
    end
    return A
end

function taylor_shift(c::Vector, a)
    K = parent(a); n = length(c)
    r = [zero(K) for _ in 1:n]
    for i in n:-1:1
        for t in n:-1:2
            r[t] = r[t-1] + a * r[t]
        end
        r[1] = a * r[1] + c[i]
    end
    return r
end
# F(s, y) = A(a + s, b + y) over K (a, b in K)
function shifted(A, a, b)
    K = parent(a)
    F = map(x -> K(x), A)
    for j in 1:size(F, 2)
        F[:, j] = taylor_shift(F[:, j], a)
    end
    for i in 1:size(F, 1)
        F[i, :] = taylor_shift(F[i, :], b)
    end
    return F
end

# series evaluation of a dense array A(k, x) at series (Ks, Xs) mod S^P
function eval_dense(A, Ks, Xs, P)
    K = parent(Ks[1])
    ni, nj = size(A)
    kp = [[i == 1 ? one(K) : zero(K) for i in 1:P]]
    for i in 2:ni
        push!(kp, smul(kp[end], Ks, P))
    end
    res = [zero(K) for _ in 1:P]
    for j in nj:-1:1
        colser = [zero(K) for _ in 1:P]
        for i in 1:ni
            c = A[i, j]
            iszero(c) && continue
            cK = K(c)
            for t in 1:P
                colser[t] += cK * kp[i][t]
            end
        end
        res = [x + y for (x, y) in zip(smul(res, Xs, P), colser)]
    end
    return res
end

function eval_mpoly(p, vals, P)   # p in QQ mpoly (universal), vals = series; powers cached
    K = parent(vals[1][1])
    vals = [length(x) >= P ? x[1:P] : vcat(x, [zero(K) for _ in 1:P-length(x)]) for x in vals]
    pw = Dict{Tuple{Int,Int},Vector{typeof(one(K))}}()
    getpw(i, n) = get!(pw, (i, n)) do
        n == 1 ? vals[i] : smul(getpw(i, n - 1), vals[i], P)
    end
    res = [zero(K) for _ in 1:P]
    for (c, e) in zip(coefficients(p), exponent_vectors(p))
        t = nothing
        for (i, ei) in enumerate(e)
            ei == 0 && continue
            t = t === nothing ? getpw(i, ei) : smul(t, getpw(i, ei), P)
        end
        cK = K(c)
        if t === nothing
            res[1] += cK
        else
            for i in 1:P
                res[i] += cK * t[i]
            end
        end
    end
    return res
end

function hull_heights(nu::Vector{Int})   # lower convex hull heights h_0..h_6 of (j, nu_j); nu may contain typemax
    pts = [(j, nu[j+1]) for j in 0:6 if nu[j+1] < typemax(Int)]
    h = fill(Rational{Int}(0), 7)
    for i in 0:6
        best = nothing
        for a in pts, b in pts
            if a[1] <= i <= b[1]
                val = a[1] == b[1] ? Rational{Int}(a[2]) : a[2] + (b[2] - a[2]) * (i - a[1]) // (b[1] - a[1])
                best = best === nothing ? val : min(best, val)
            end
        end
        h[i+1] = best === nothing ? typemax(Int) // 1 : best
    end
    return h
end

# ---- setup for the base ----
const isinf_base = BASE == "inf"
if isinf_base
    K0, alpha = number_field(QXv - 1, "al"; cached = false)
    alpha = zero(K0)
    Lpoly = nothing
else
    RK1, kk = polynomial_ring(QQ, "k")
    Lpoly = Meta.parse(replace(BASE, r"(\d+)" => s"big(\1)")) |> ex -> (@eval k -> $ex)
    Lp = Base.invokelatest(Lpoly, QXv)
    K0, alpha = number_field(Lp, "al"; cached = false)
end
dL = degree(K0)
const is_k1 = !isinf_base && Lp == QXv - 1
println("BASE ", BASE, "  degree ", dL, "  MODE ", MODE, "  P ", P0)

AC = dense(C, 48, 29; revk = isinf_base)
AV = [dense(vi, 14, 8; revk = isinf_base) for vi in v]
ACx = dense(C, 48, 29; revk = isinf_base, revx = true)
AVx = [dense(vi, 14, 8; revk = isinf_base, revx = true) for vi in v]

# polynomial in X over K0: A(alpha, X)
const RFX, _ = polynomial_ring(K0, "X"; cached = false)
function fibre_poly(A)
    R = RFX
    return R([sum(K0(A[i, j]) * alpha^(i - 1) for i in 1:size(A, 1)) for j in 1:size(A, 2)])
end
Cf = fibre_poly(AC)
degCf = degree(Cf)
println("deg_x C(alpha, X) = ", degCf, "  multiplicity at x = oo: ", 29 - degCf)

centre_poly = if MODE == "all"
    Cf
else
    Vf = [fibre_poly(a) for a in AV]
    g1 = gcd(Cf, Vf[1] * Vf[5])
    println("target: gcd with v1 v5 done, degree ", degree(g1)); flush(stdout)
    if MODE == "target1"
        # only the centres with v1 v5 = 0 (this includes the points where all five coordinates vanish)
        g1
    else
    # rank-loss centres: common roots of C and all seven cofactors of v(alpha, X)
    Rf = parent(Cf)
    mf = [evaluate(mj, Vf) for mj in mcof]
    g2 = Cf
    for mj in mf
        global g2 = gcd(g2, mj)
    end
    println("target: deg gcd(C, v1 v5) = ", degree(g1), "   deg gcd(C, all cofactors) = ", degree(g2)); flush(stdout)
    lcm(g1, g2)
    end
end
sq = degree(centre_poly) > 0 ? divexact(centre_poly, gcd(centre_poly, derivative(centre_poly))) : centre_poly

global places = []      # records
global totweight_e = 0

function record_leaf(Kl, stack, Fleaf, chart, a0, b0, mult_info)
    P = P0
    while true
        Y = leaf_root(Fleaf, P)
        # unwind: (s_i, y_i) as (lambda_i S^e_i, series), precision tracked
        lam = one(Kl); e = 1; ys = Y; prec = P
        for (p, q, u, vv, xi) in reverse(stack)
            xinv = inv(xi)
            xp(t) = t >= 0 ? xi^t : xinv^(-t)
            newlam = xp(vv) * lam^q
            shift = p * e
            c = xp(u) * lam^p
            ny = [zero(Kl) for _ in 1:(prec+shift)]
            for t in 1:prec
                ny[t+shift] = c * ((t == 1 ? one(Kl) : zero(Kl)) + ys[t])
            end
            # (1 + y) beyond prec is unknown: ny known mod S^(prec + shift)
            ys = ny; prec = prec + shift; lam = newlam; e = q * e
        end
        Ptot = prec
        # series of the chart coordinates: first = a0 + lam S^e, second = b0 + ys
        Ks = [zero(Kl) for _ in 1:Ptot]; Ks[1] += a0
        if e + 1 <= Ptot
            Ks[e+1] += lam
        end
        Xs = copy(ys); Xs[1] += b0
        AC_, AV_ = chart == :finite ? (AC, AV) : (ACx, AVx)
        cval = eval_dense(AC_, Ks, Xs, Ptot)
        @assert all(iszero, cval) "curve equation not satisfied by the expansion"
        vs = [eval_dense(a, Ks, Xs, Ptot) for a in AV_]
        o = [sord(x) for x in vs]
        mu = minimum(o)
        if mu >= Ptot - 1
            P *= 2; println("  precision up -> ", P); continue
        end
        Pn = Ptot - mu
        vn = [x[mu+1:end] for x in vs]
        w = [sord(x) for x in vn]
        ms = [eval_mpoly(mj, vn, Pn) for mj in mcof]
        nu = [sord(x) for x in ms]
        if any(>=(Pn), nu) || any(>=(Pn), w)
            if P >= 4000
                error("precision limit")
            end
            P *= 2; println("  precision up -> ", P); continue
        end
        # primitivity check: gcd of e and the exponents of nonzero terms of the coordinates
        g = e
        for x in vcat(vs, [Xs])
            for t in 1:Ptot
                if !iszero(x[t]) && t > 1
                    g = gcd(g, t - 1)
                end
            end
        end
        @assert g == 1 "parametrization not primitive"
        h = hull_heights(nu)
        bound = 2 * sum(h[2:6]) - 10 * w[1] - 5 * w[5]
        if Pn < Int(ceil(bound)) + 10 * w[1] + 5 * w[5] + 6 && P < 1000
            P *= 2; println("  precision up (for ord D_*) -> ", P); continue
        end
        avec = [KVEC[j] * one(Kl) for j in 1:7]
        aser = [[avec[j] * x for x in ms[j]] for j in 1:7]
        Pd = min(Pn, Int(ceil(bound)) + 10 * w[1] + 5 * w[5] + 6)
        dser = eval_mpoly(dsc, aser, Pd)
        od = sord(dser)
        ordDstar = od >= Pd ? missing : od - 10 * w[1] - 5 * w[5]
        wt = degree(Kl)
        cls = w[1] > 0 || w[5] > 0 ? "outer" : (all(>(0), nu) ? "rankloss" : (is_k1 ? "k=1" : "other"))
        rec = (weight = wt, e = e, w = w, nu = nu, bound = bound, ordD = ordDstar, cls = cls, info = mult_info)
        push!(places, rec)
        global totweight_e += wt * e
        println("  PLACE weight ", wt, " e ", e, " w ", w, " nu(m) ", nu, " hull-bound ", bound,
                " ord D_* ", ordDstar, " class ", cls, "  ", mult_info); flush(stdout)
        return
    end
end

function expand(F, Kc, stack, chart, a0, b0, info)
    m = findfirst(!iszero, F[1, :]) - 1
    if m == 1
        record_leaf(Kc, stack, F, chart, a0, b0, info)
        return
    end
    o = ords(F)[1:m+1]
    hull = lower_hull(o, m)
    for t in 1:length(hull)-1
        (ja, oa), (jb, ob) = hull[t], hull[t+1]
        dj = jb - ja; dO = oa - ob
        g = gcd(dj, dO); q = div(dj, g); p = div(dO, g)
        l = q * oa + p * ja
        psi = [zero(Kc) for _ in 0:div(dj, q)]
        for j in ja:q:jb
            num = l - p * j
            if num % q == 0
                oo = div(num, q)
                if 0 <= oo < size(F, 1)
                    psi[div(j - ja, q)+1] = F[oo+1, j+1]
                end
            end
        end
        @assert !iszero(psi[1]) && !iszero(psi[end])
        ps = polyK(psi)
        for (mult, phi) in sqfree_decomp(ps)
            gu, uu, vv0 = gcdx(q, p)     # uu*q + vv0*p = 1  -> u = uu, v = -vv0
            @assert gu == 1
            u = uu; vv = -vv0
            for (K2, img, xi) in adjoin_roots(vecK(phi))
                F2 = K2 === Kc ? F : embed_arr(F, img)
                st2 = [(a, b, c, d, K2 === Kc ? x : embed(x, img)) for (a, b, c, d, x) in stack]
                a2 = K2 === Kc ? a0 : embed(a0, img)
                b2 = K2 === Kc ? b0 : embed(b0, img)
                G = duval_subst(F2, p, q, u, vv, xi, l)
                mG = findfirst(!iszero, G[1, :]) - 1
                @assert mG == mult
                expand(G, K2, vcat(st2, [(p, q, u, vv, xi)]), chart, a2, b2, info * " slope $p/$q")
            end
        end
    end
end

# finite centres
global ncentres_weight = 0
if degree(sq) > 0
    for (K1, img, x0) in adjoin_roots(vecK(sq))
        a1 = embed(alpha, img)
        F = shifted(AC, a1, x0)
        m = findfirst(!iszero, F[1, :]) - 1
        global ncentres_weight += m * degree(K1)
        if m == 1
            # simple centre: s = k - alpha is a uniformizer; if v1 v5 != 0 and D != 0 at the point, all orders are 0
            vpt = [sum(K1(A[i, j]) * a1^(i - 1) * x0^(j - 1) for i in 1:size(A, 1), j in 1:size(A, 2)) for A in AV]
            if !iszero(vpt[1]) && !iszero(vpt[5])
                mpt = [evaluate(mj, vpt) for mj in mcof]
                dpt = evaluate(dsc, [KVEC[j] * mpt[j] for j in 1:7])
                if !iszero(dpt)
                    push!(places, (weight = degree(K1), e = 1, w = [0, 0, 0, 0, 0], nu = [sord([x]) for x in mpt],
                                   bound = 0 // 1, ordD = 0, cls = "skipped-simple", info = "simple centre"))
                    global totweight_e += degree(K1)
                    println("CENTRE field degree ", degree(K1), " simple, v1 v5 D_* units: order 0 (skipped)")
                    continue
                end
            end
        end
        before = totweight_e
        println("CENTRE field degree ", degree(K1), " multiplicity ", m)
        expand(F, K1, [], :finite, a1, x0, "centre deg $(degree(K1)) mult $m")
        @assert totweight_e - before == m * degree(K1) "place count mismatch at a centre"
    end
end
# centre x = oo
if degCf < 29
    F = shifted(ACx, alpha, zero(K0))
    m = findfirst(!iszero, F[1, :]) - 1
    @assert m == 29 - degCf
    global ncentres_weight += m * dL
    before = totweight_e
    println("CENTRE x = oo, multiplicity ", m)
    expand(F, K0, [], :xinf, alpha, zero(K0), "x=oo mult $m")
    @assert totweight_e - before == m * dL
end
println("sum of weight*e over expanded centres = ", totweight_e, "   (29 * deg L = ", 29 * dL, ")")
for cls in ["outer", "rankloss", "k=1", "other", "skipped-simple"]
    sel = [r for r in places if r.cls == cls]
    isempty(sel) && continue
    nb = sum(r.weight for r in sel)
    sb = sum(r.weight * r.bound for r in sel)
    sd = any(r -> r.ordD === missing, sel) ? missing : sum(r.weight * r.ordD for r in sel)
    pos = [r for r in sel if r.bound > 0 || (r.ordD !== missing && r.ordD > 0)]
    npos = isempty(pos) ? 0 : sum(r.weight for r in pos)
    println("CLASS ", cls, ": places ", nb, " (with positive order ", npos, ")  sum hull-bound ", sb, "  sum ord D_* ", sd)
end
println("bound == ord D_* at every place: ", all(r -> r.ordD !== missing && r.bound == r.ordD, places))
