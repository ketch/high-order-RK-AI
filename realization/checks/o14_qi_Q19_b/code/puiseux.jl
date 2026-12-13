# Rational Newton-Puiseux expansions (Duval's substitution s = xi^v s'^q, y = xi^u s'^p (1 + y'),
# u q - v p = 1) of the regular curve over one opening base, with exact arithmetic over number
# fields, and the order of D_* = D(v)/(v_1^10 v_5^5) on every branch.
include(joinpath(@__DIR__, "nf.jl"))
include(joinpath(@__DIR__, "universal.jl"))
include(joinpath(@__DIR__, "kseries.jl"))
const EXACT = 10^9
const VERBOSE = Ref(haskey(ENV, "PUISEUX_VERBOSE"))
const MAXFIELD = Ref(haskey(ENV, "PUISEUX_MAXFIELD") ? parse(Int, ENV["PUISEUX_MAXFIELD"]) : typemax(Int))
const SKIPPED = []          # sentinel precision for exactly known polynomials

mutable struct St
    K; img0                 # current field; image of gen(K0) in K (nothing if K0 = QQ)
    Rs                      # K[s]
    f::Vector               # f[j+1]: coefficient of y^j (poly in s), known mod s^Bf
    Bf::Int
    mu::Int
    lam; N::Int             # t = lam * s^N
    A; Bc; Bm::Int          # chart coordinate X = A(s) + Bc s^Bm y
    path::String
end

sord(p) = iszero(p) ? typemax(Int) : (i = 0; while iszero(coeff(p, i)); i += 1; end; i)
trunc(p, n) = n >= EXACT ? p : truncate(p, n)
function shiftdown(p, c)     # p / s^c, asserting divisibility
    R = parent(p)
    for i in 0:c-1; @assert iszero(coeff(p, i)) "shiftdown: nonzero coefficient below $c"; end
    R([coeff(p, i) for i in c:degree(p)])
end

function mapstate_field(st, K2, img)
    Rs2, _ = polynomial_ring(K2, "s"; cached = false)
    same = (K2 === st.K)
    mp(c) = same ? c : mapel(c, K2, img)
    mpp(P) = same ? P : Rs2([mp(coeff(P, i)) for i in 0:degree(P)])
    img0 = st.img0 === nothing ? nothing : (same ? st.img0 : mapel(st.img0, K2, img))
    (Rs2, mp, mpp, img0)
end

# lower hull of the points (ord f_j, j), j = 0..mu, from (0, mu) to (ord f_0, 0)
function hull(ords, mu)
    pts = [(ords[j+1], j) for j in 0:mu if ords[j+1] < typemax(Int)]
    cur = (0, mu); H = [cur]
    while cur[2] > 0
        best = nothing; bs = nothing
        for p in pts
            p[2] < cur[2] || continue
            sl = (p[1] - cur[1]) // (cur[2] - p[2])
            if bs === nothing || sl < bs || (sl == bs && p[2] < best[2]); bs = sl; best = p; end
        end
        cur = best; push!(H, cur)
    end
    H
end

function substitute(st, p, q, c, psi, m, Bcap)
    K2, img, xi = extend(psi)
    Rs2, mp, mpp, img0 = mapstate_field(st, K2, img)
    s2 = gen(Rs2)
    g, a, b = gcdx(q, p)            # a q + b p = 1
    @assert g == 1
    u = a; v = -b                   # u q - v p = 1
    xv = xi^v; xu = xi^u
    Bnew = st.Bf >= EXACT ? EXACT : q * st.Bf
    lim = min(Bnew, Bcap + c)       # keep coefficients below s'^lim before dividing by s'^c
    deg = length(st.f) - 1
    gs = Vector{typeof(s2)}(undef, deg + 1)
    for j in 0:deg
        fj = st.f[j+1]
        cs = [zero(K2) for _ in 0:(q * max(degree(fj), 0) + p * j)]
        xvp = one(K2)
        for i in 0:max(degree(fj), -1)
            ci = coeff(fj, i)
            iszero(ci) || (cs[q*i+p*j+1] = mp(ci) * xvp * xu^j)
            xvp *= xv
        end
        gs[j+1] = trunc(Rs2(cs), lim)
    end
    fnew = Vector{typeof(s2)}(undef, deg + 1)
    for l in 0:deg
        acc = zero(Rs2)
        for j in l:deg
            iszero(gs[j+1]) || (acc += binomial(j, l) * gs[j+1])
        end
        fnew[l+1] = shiftdown(trunc(acc, lim), c)
    end
    Bf2 = lim >= EXACT ? EXACT : lim - c
    # chart coordinate
    Am = mpp(st.A)
    Anew = zero(Rs2); xvp = one(K2)
    for i in 0:max(degree(Am), -1)
        Anew += coeff(Am, i) * xvp * s2^(q * i); xvp *= xv
    end
    Bcn = mp(st.Bc) * xv^st.Bm * xu
    Anew += Bcn * s2^(q * st.Bm + p)
    lam2 = mp(st.lam) * xv^st.N
    st2 = St(K2, img0, Rs2, fnew, Bf2, m, lam2, q * st.N, Anew, Bcn, q * st.Bm + p,
             string(st.path, " | slope ", p, "/", q, ", deg ", degree(psi), " mult ", m))
    # consistency: f'(0, y') has a root of exact multiplicity m at 0
    ords = [sord(fnew[j+1]) for j in 0:m]
    @assert ords[m+1] == 0 "substitution: f'_m(0) = 0"
    @assert all(o >= 1 for o in ords[1:m]) "substitution: lower terms not divisible by s"
    st2
end

function process!(st, Vch, leaves, Bcap, Pcap)
    if st.mu == 1
        push!(leaves, leaf(st, Vch, Pcap)); return
    end
    ords = [j + 1 <= length(st.f) ? sord(trunc(st.f[j+1], st.Bf)) : typemax(Int) for j in 0:st.mu]
    ords[1] < st.Bf || error("precision too low at ", st.path, ": f(s,0) = 0 mod s^", st.Bf)
    H = hull(ords, st.mu)
    Kz, Z = polynomial_ring(st.K, "Z"; cached = false)
    for e in 1:length(H)-1
        (i1, j1), (i2, j2) = H[e], H[e+1]
        dt = i2 - i1; dy = j1 - j2; g = gcd(dt, dy); q = div(dy, g); p = div(dt, g)
        c = q * i1 + p * j1
        Phi = zero(Kz)
        for j in j2:j1
            (j - j2) % q == 0 || continue
            i = c - p * j
            i % q == 0 || continue
            i = div(i, q)
            i >= 0 || continue
            Phi += coeff(st.f[j+1], i) * Z^div(j - j2, q)
        end
        @assert degree(Phi) == div(dy, q) && !iszero(coeff(Phi, 0))
        tf = time(); fl = factor_over(Phi)
        VERBOSE[] && (println("    [node mu ", st.mu, " field deg ", absdeg(st.K), " Bf ", st.Bf, "] edge slope ", p, "/", q,
                              " Phi deg ", degree(Phi), " factors ", [(degree(a), b) for (a, b) in fl], " (", round(time() - tf, digits = 1), " s)"); flush(stdout))
        for (psi, m) in fl
            if absdeg(st.K) * degree(psi) > MAXFIELD[]
                VERBOSE[] && (println("      skipped: factor of degree ", degree(psi), " would need field degree ", absdeg(st.K) * degree(psi)); flush(stdout))
                push!(SKIPPED, (st.path, degree(psi), m, q, absdeg(st.K) * degree(psi) * m * q * st.N))   # geometric roots skipped
                continue
            end
            ts = time()
            st2 = substitute(st, p, q, c, psi, m, Bcap)
            VERBOSE[] && (println("      substituted: new field deg ", absdeg(st2.K), " mu ", m, " (", round(time() - ts, digits = 1), " s)"); flush(stdout))
            process!(st2, Vch, leaves, Bcap, Pcap)
        end
    end
end

# series helpers (truncated polynomials)
mlow(a, b, n) = mullow(a, b, n)
function sinv(a, n)            # inverse of a unit power series mod s^n
    R = parent(a); c0 = coeff(a, 0); @assert !iszero(c0)
    x = R(inv(c0)); prec = 1
    while prec < n
        prec = min(2 * prec, n)
        x = truncate(x * (2 - mlow(a, x, prec)), prec)
    end
    x
end

# e_I of the README table (and zero for singletons and {1,5}); keys are sorted index strings
const ETAB = Dict("1"=>0, "2"=>0, "3"=>0, "4"=>0, "5"=>0, "15"=>0, "12"=>10, "45"=>9, "123"=>20, "125"=>10,
                  "145"=>10, "345"=>18, "1234"=>28, "1235"=>20, "1245"=>20, "1345"=>20, "2345"=>27)
function bcharge(w)
    tot = 0
    for h in 1:maximum(w)
        I = [i for i in 1:5 if w[i] >= h]
        (1 in I || 5 in I) || continue
        key = join(I)
        haskey(ETAB, key) || error("level set $key not in the flag table")
        tot += ETAB[key]
    end
    tot
end

# multivariate Horner evaluation of a polynomial with rational coefficients at truncated series
function mtree(poly)
    terms = [(collect(ev), cf) for (ev, cf) in zip(exponent_vectors(poly), coefficients(poly))]
    build(ts, i) = i > length(ts[1][1]) ? sum(t[2] for t in ts) :
        Dict(d => build([t for t in ts if t[1][i] == d], i + 1) for d in unique(t[1][i] for t in ts))
    build(terms, 1)
end
function heval(node, vals, P, conv, i = 1)
    node isa Dict || return conv(node)
    md = maximum(keys(node))
    acc = heval(node[md], vals, P, conv, i + 1)
    for d in md-1:-1:0
        acc = mlow(acc, vals[i], P)
        haskey(node, d) && (acc += heval(node[d], vals, P, conv, i + 1))
    end
    acc
end
const MCOF = cofactors()
const D6 = disc6()
const MTREES = [mtree(mi) for mi in MCOF]
const D6TREE = mtree(D6)

function kheval(ctx, node, vals, P, i = 1)
    node isa Dict || return kconst(ctx, ctx.K(node))
    md = maximum(keys(node))
    acc = kheval(ctx, node[md], vals, P, i + 1)
    for d in md-1:-1:0
        acc = kmul(ctx, acc, vals[i], P)
        haskey(node, d) && (acc += kheval(ctx, node[d], vals, P, i + 1))
    end
    acc
end

# leaf: adaptive precision P = 32, 64, ... until every order is determined (or Pcap / Bf reached)
function leaf(st, Vch, Pcap)
    Pmax = min(st.Bf, Pcap)
    P = min(32, Pmax)
    while true
        r = leaf_at(st, Vch, P)
        (r.exact || P >= Pmax) && return r
        P = min(2P, Pmax)
    end
end

function leaf_at(st, Vch, P)
    K = st.K; ctx = kctx(K)
    @assert !iszero(coeff(st.f[2], 0))
    fk = [kpack(ctx, truncate(fj, P)) for fj in st.f]
    F(y) = (acc = zero(ctx.Qz); for j in length(fk)-1:-1:0; acc = kmul(ctx, acc, y, P) + fk[j+1]; end; ktrunc(ctx, acc, P))
    Fy(y) = (acc = zero(ctx.Qz); for j in length(fk)-1:-1:1; acc = kmul(ctx, acc, y, P) + j * fk[j+1]; end; ktrunc(ctx, acc, P))
    y = zero(ctx.Qz)
    for it in 1:80
        y = y - kmul(ctx, F(y), kinv(ctx, Fy(y), P), P)
        iszero(F(y)) && break
        it == 80 && error("Newton did not converge")
    end
    @assert iszero(F(y))                                   # y(s) is the root mod s^P (Hensel)
    Pv = P + st.Bm                                         # X known mod s^Pv
    s = gen(st.Rs)
    Xk = ktrunc(ctx, kpack(ctx, st.A) + kmul(ctx, kpack(ctx, st.Bc * s^st.Bm), y, Pv), Pv)
    mp(c) = st.img0 === nothing ? K(c) : mapel(c, K, st.img0)
    tk = kpack(ctx, st.lam * s^st.N)
    Xp = [kconst(ctx, one(K))]; for b in 1:8; push!(Xp, kmul(ctx, Xp[end], Xk, Pv)); end
    tp = [kconst(ctx, one(K))]; for a in 1:14; push!(tp, kmul(ctx, tp[end], tk, Pv)); end
    V = map(Vch) do M
        acc = zero(ctx.Qz)
        for b in 0:size(M, 2)-1
            cb = zero(ctx.Qz)
            for a in 0:size(M, 1)-1
                iszero(M[a+1, b+1]) || (cb += kmul(ctx, kconst(ctx, mp(M[a+1, b+1])), tp[a+1], Pv))
            end
            iszero(cb) || (acc += kmul(ctx, cb, Xp[b+1], Pv))
        end
        ktrunc(ctx, acc, Pv)
    end
    wv = [kord(ctx, x) for x in V]
    w = minimum(wv)
    if any(x -> x >= Pv, wv)
        return (exact = false, path = st.path, weight = absdeg(K), N = st.N, w = w, wn = wv .- w, ordD = 0, ordstar = 0, b = 0, extra = 0, prec = 0, cof_ords = Int[], adm = "undetermined")
    end
    P2 = Pv - w
    vn = [ktrunc(ctx, kshift(ctx, x, w), P2) for x in V]
    wn = wv .- w
    ms = [kheval(ctx, MT, vn, P2) for MT in MTREES]
    a = [kconst(ctx, K(Kend[i+1])) for i in 0:6]
    a = [kmul(ctx, a[i+1], ms[i+1], P2) for i in 0:6]
    D = kheval(ctx, D6TREE, a, P2)
    oD = kord(ctx, ktrunc(ctx, D, P2)); exact = oD < P2
    oD = min(oD, P2)
    ostar = oD - 10 * wn[1] - 5 * wn[5]
    b = bcharge(wn)
    # shape at the point (s = 0): can it carry a repeated nonzero scale with rank six?
    adm = "outer coordinate zero"
    if wn[1] == 0 && wn[5] == 0
        Kc, cc = polynomial_ring(K, "c"; cached = false)
        Phi0 = sum(kchunk(ctx, a[i+1], 0) * cc^i for i in 0:6)
        if iszero(Phi0)
            adm = "rank loss (all cofactors vanish)"
        else
            g = gcd(Phi0, derivative(Phi0))
            if degree(g) == 0 && degree(Phi0) >= 5
                adm = "no repeated scale"
            elseif degree(g) == 0
                adm = "no finite repeated scale (degree drop $(6 - degree(Phi0)))"
            else
                g0 = g; while iszero(coeff(g0, 0)); g0 = divexact(g0, cc); end
                adm = degree(g0) == 0 ? "repeated scale only at c = 0" : "POSSIBLE repeated nonzero scale"
            end
        end
    end
    (path = st.path, weight = absdeg(K), N = st.N, w = w, wn = wn, ordD = oD, exact = exact, ordstar = ostar,
     b = b, extra = ostar - b, prec = P2, cof_ords = [min(kord(ctx, ktrunc(ctx, x, P2)), P2) for x in ms], adm = adm)
end
