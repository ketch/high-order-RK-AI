# Independent check of the fixed-fibre exclusion (cgpt/order14-24/interior/last_pair/README.md,
# "A1. Fixed opening fibres and orders at their branches", first paragraph), with own code.
#
# For an opening base L(k) (irreducible over Q, root alpha, K0 = Q(alpha)):
#   W := C(alpha, x) in K0[x];
#   remove (exactly, over K0) factors g with g | W and g | G for a guard G in {x, v_1, v_5},
#   and factors g with g | W and g | m_j for all seven raw cofactors m_j (rank < 6);
#   at a degree-one place (p, k0) of K0 test: deg Wbar = deg W and gcd(Wbar, Dbar) = 1,
#   where D(x) = Disc_6(K_1 m_0, ..., K_7 m_6) at (alpha, x) is the homogeneous sextic discriminant.
# Candidates for the factors g are found by a modular gcd over F_p[t]/(Lbar) and rational
# reconstruction; every factor used is verified exactly over K0 (remainder zero, product checked).
#
# Data: C, v_1..v_5 from regular_polys.txt (team rebuild, realization/checks/o14_branch2_b/jl/regular.jl).
using Nemo

const QA, alpha = polynomial_ring(QQ, "α")     # elements of Q[α]; reduced mod L they represent K0

# ---------------------------------------------------------------- data
function parse_bivar(line)
    d = Dict{Tuple{Int,Int},QQFieldElem}()
    isempty(strip(line)) && return d          # zero polynomial
    for t in split(strip(line), ";")
        ev, cf = split(t, ":")
        e1, e2 = parse.(Int, split(ev, ","))
        n, dd = split(cf, "/")
        d[(e1, e2)] = QQ(parse(BigInt, n), parse(BigInt, dd))
    end
    d
end
# bivariate polynomial as vector (index j+1 <-> x^j) of polynomials in k (stored in QA)
function by_x(d)
    dx = maximum(e[2] for e in keys(d))
    out = [zero(QA) for _ in 0:dx]
    for ((i, j), c) in d
        out[j+1] += c * alpha^i
    end
    out
end
function load_data(path)
    L = readlines(path)
    C = by_x(parse_bivar(L[1]))
    v = [by_x(parse_bivar(L[1+i])) for i in 1:5]
    C, v
end
# parse an integer polynomial in 'a' such as "108*a^8 - 1053*a^6 + 567*a^5 - 3" (boundary-bases.json)
function parse_apoly(s)
    s = replace(s, " " => "")
    s = replace(s, "-" => "+-")
    p = zero(QA)
    for t in split(s, "+")
        isempty(t) && continue
        sgn = 1
        if startswith(t, "-"); sgn = -1; t = t[2:end]; end
        if occursin("a", t)
            parts = split(t, "*")
            c = length(parts) == 2 ? parse(BigInt, parts[1]) : big(1)
            mono = parts[end]
            e = occursin("^", mono) ? parse(Int, split(mono, "^")[2]) : 1
            @assert startswith(mono, "a")
            p += sgn * c * alpha^e
        else
            p += sgn * parse(BigInt, t)
        end
    end
    p
end
function load_bases(path)
    s = read(path, String)
    m = match(r"\"factors\"\s*:\s*\[(.*)\]"s, s)
    [parse_apoly(String(x.captures[1])) for x in eachmatch(r"\"([^\"]*)\"", m.captures[1])]
end

# ---------------------------------------------------------------- universal polynomials
const RV, vv = polynomial_ring(QQ, ["v1", "v2", "v3", "v4", "v5"])
const RA, aa = polynomial_ring(QQ, ["a0", "a1", "a2", "a3", "a4", "a5", "a6"])
const Kend = [1, -27, 225, -825, 1485, -1287, 429]          # K = sum_{j=1}^7 K_j t^j

# raw signed maximal minors m_0..m_6 of Q_2(v) = [v, tv, t^2 v, Jv, tJv, J^2 v] (rows t^1..t^7)
function universal_minors()
    vt = [vv[1], vv[2], vv[3], vv[4], vv[5], zero(RV), zero(RV)]   # index r <-> t^r
    sh(f) = [zero(RV); f[1:6]]
    J(f) = [zero(RV); [f[r] * QQ(1, r + 1) for r in 1:6]]
    @assert iszero(vt[7]) && iszero(sh(vt)[7] - vt[6])
    cols = [vt, sh(vt), sh(sh(vt)), J(vt), sh(J(vt)), J(J(vt))]
    M = [cols[c][r] for r in 1:7, c in 1:6]
    [(-1)^(r - 1) * det(matrix(RV, 6, 6, [M[s, c] for s in 1:7 if s != r for c in 1:6])) for r in 1:7]
end
# homogeneous discriminant of the binary sextic sum a_i c^i (up to sign): Res(f, f')/a_6
function universal_disc6()
    Rc, c = polynomial_ring(RA, "c")
    f = sum(aa[i+1] * c^i for i in 0:6)
    divexact(resultant(f, derivative(f)), aa[7])
end
function universal_disc5()
    Rc, c = polynomial_ring(RA, "c")
    f = sum(aa[i+1] * c^i for i in 0:5)
    divexact(resultant(f, derivative(f)), aa[6])
end

# term list of a multivariate polynomial: (coefficient, exponent vector)
terms_of(P) = [(c, e) for (c, e) in zip(coefficients(P), exponent_vectors(P))]

# evaluate term list at values vals in a ring given by mul/one; powers cached
function eval_terms(T, vals, mul, add, scal, one_)
    nv = length(vals)
    maxe = [maximum((e[i] for (_, e) in T); init = 0) for i in 1:nv]
    pw = [Any[one_] for _ in 1:nv]
    for i in 1:nv, k in 1:maxe[i]
        push!(pw[i], mul(pw[i][end], vals[i]))
    end
    acc = nothing
    for (c, e) in T
        t = nothing
        for i in 1:nv
            e[i] == 0 && continue
            t = t === nothing ? pw[i][e[i]+1] : mul(t, pw[i][e[i]+1])
        end
        t === nothing && (t = one_)
        t = scal(c, t)
        acc = acc === nothing ? t : add(acc, t)
    end
    acc
end

# ---------------------------------------------------------------- exact arithmetic over K0 = Q[α]/L
fibre(P::Vector, L) = (w = [rem(c, L) for c in P]; while length(w) > 1 && iszero(w[end]); pop!(w); end; w)
xdeg(w) = length(w) - 1
isz(w) = all(iszero, w)

# division of A by a monic g in K0[x]; returns (Q, R)
function divrem_K0(A::Vector, g::Vector, L)
    @assert isone(g[end])
    A = copy(A); dg = length(g) - 1; dq = length(A) - 1 - dg
    dg == 0 && return (A, [zero(QA)])
    dq < 0 && return ([zero(QA)], A)
    Q = [zero(QA) for _ in 0:dq]
    for j in dq:-1:0
        c = A[j+dg+1]
        Q[j+1] = c
        iszero(c) && continue
        for i in 0:dg
            A[j+i+1] = rem(A[j+i+1] - c * g[i+1], L)
        end
        @assert iszero(A[j+dg+1])
    end
    R = A[1:max(dg, 1)]
    Q, R
end
function mul_K0(A::Vector, B::Vector, L)
    out = [zero(QA) for _ in 1:(length(A)+length(B)-1)]
    for i in eachindex(A), j in eachindex(B)
        out[i+j-1] += A[i] * B[j]
    end
    [rem(c, L) for c in out]
end
add_K0(A, B) = (n = max(length(A), length(B)); [(i <= length(A) ? A[i] : zero(QA)) + (i <= length(B) ? B[i] : zero(QA)) for i in 1:n])
trim(w) = (w = copy(w); while length(w) > 1 && iszero(w[end]); pop!(w); end; w)
mulmod_K0(A, B, g, L) = divrem_K0(mul_K0(A, B, L), g, L)[2]

# ---------------------------------------------------------------- reduction modulo p
# QQ -> F_p, failing (nothing) if p divides the denominator
function redq(F, c::QQFieldElem)
    d = F(denominator(c))
    iszero(d) && return nothing
    F(numerator(c)) / d
end
# element of Q[α] (rational coefficients) -> element of a ring S via the image a of α
function redQA(F, S_one, a, c)
    r = zero(S_one)
    for i in degree(c):-1:0
        q = redq(F, coeff(c, i)); q === nothing && return nothing
        r = r * a + q * S_one
    end
    r
end

# modular gcd candidate over F_p[t]/(Lbar) = product of fields, one prime.
# which: :x, :v1, :v5, :rank. Returns (degree, matrix of residues (deg g+1) x n) or nothing (bad prime).
function modgcd_prime(W, which, v, L, p, minorsT)
    F = Nemo.Native.GF(p)
    Ft, t = polynomial_ring(F, "t")
    n = degree(L)
    Lc = [redq(F, coeff(L, i)) for i in 0:n]
    any(isnothing, Lc) && return nothing
    Lb = Ft(Lc)
    (degree(Lb) != n || degree(gcd(Lb, derivative(Lb))) > 0) && return nothing
    fac = factor(Lb)
    comps = [(f, e) for (f, e) in fac]
    @assert all(e == 1 for (_, e) in comps)
    results = []
    for (f, _) in comps
        Fq, a = Nemo.Native.finite_field(f, "a")
        Fx, x = polynomial_ring(Fq, "x")
        red(c) = redQA(F, one(Fq), a, c)
        Wc = [red(c) for c in W]
        any(isnothing, Wc) && return nothing
        Wb = Fx(Wc)
        degree(Wb) != length(W) - 1 && return nothing
        Wb = divexact(Wb, leading_coefficient(Wb))
        G = if which isa Vector        # generic list of bivariate polynomials (by_x form): gcd with all
            gg = zero(Fx)
            for P in which
                pc = [red(c) for c in P]; any(isnothing, pc) && return nothing
                gg = gcd(gg, rem(Fx(pc), Wb))
            end
            gg
        elseif which == :x
            x
        elseif which == :v1 || which == :v5
            vi = v[which == :v1 ? 1 : 5]
            vc = [red(c) for c in vi]; any(isnothing, vc) && return nothing
            Fx(vc)
        else
            vb = Any[]
            for i in 1:5
                vc = [red(c) for c in v[i]]; any(isnothing, vc) && return nothing
                push!(vb, rem(Fx(vc), Wb))
            end
            mm = (a_, b_) -> mulmod(a_, b_, Wb)
            g = Wb
            for T in minorsT
                mj = eval_terms(T, vb, mm, +, (c, y) -> (Fq(numerator(c)) / Fq(denominator(c))) * y, one(Fx))
                g = gcd(g, rem(mj, Wb))
                degree(g) == 0 && break
            end
            g
        end
        g = gcd(Wb, G)
        degree(g) > 0 && (g = divexact(g, leading_coefficient(g)))
        push!(results, (f, Fq, g))
    end
    degs = [degree(r[3]) for r in results]
    all(==(degs[1]), degs) || return (minimum(degs), nothing, :mixed)
    d = degs[1]
    # CRT the coefficients (each in F_p[t]/(f)) to F_p[t]/(Lb)
    idem = []
    for (f, _, _) in results
        cof = divexact(Lb, f)
        push!(idem, mulmod(cof, invmod(rem(cof, f), f), Lb))
    end
    M = zeros(Int, d + 1, n)
    for j in 0:d
        acc = zero(Ft)
        for (r, (f, Fq, g)) in enumerate(results)
            c = coeff(g, j)
            cp = Ft([F(ZZ(Nemo.coeff(c, i))) for i in 0:degree(f)-1])
            acc += cp * idem[r]
        end
        acc = rem(acc, Lb)
        for i in 0:n-1
            M[j+1, i+1] = Int(Nemo.data(coeff(acc, i)))
        end
    end
    (d, M, :ok)
end

function ratrec(a::ZZRingElem, m::ZZRingElem)
    try
        return reconstruct(a, m)
    catch
        return nothing
    end
end

# find an exact factor g (monic in K0[x]) with g | W and g | guard(s); verified exactly.
# returns g or nothing (if the modular gcd has degree 0 at several good primes).
function exact_gcd(W, which, v, L, minorsT; p0 = ZZ(2)^61, maxprimes = 4000, io = stdout)
    n = degree(L)
    p = next_prime(p0)
    best = typemax(Int); res = ZZRingElem[]; mod = ZZ(1); Mres = nothing
    nprimes = 0; good = 0; last = nothing
    while nprimes < maxprimes
        p = next_prime(p + 1); nprimes += 1
        r = modgcd_prime(W, which, v, L, Int(p), minorsT)
        r === nothing && continue
        d, M, st = r
        st == :mixed && continue
        if d < best
            best = d; mod = ZZ(1); Mres = nothing; good = 0
        end
        d > best && continue
        good += 1
        if best == 0
            good >= 3 && return nothing
            continue
        end
        if Mres === nothing
            Mres = ZZ.(M); mod = ZZ(p)
        else
            for idx in eachindex(Mres)
                Mres[idx] = crt(Mres[idx], mod, ZZ(M[idx]), ZZ(p))
            end
            mod *= p
        end
        # try a reconstruction every few primes
        if good % 4 == 0
            Q = [ratrec(x, mod) for x in Mres]
            any(isnothing, Q) && continue
            if last !== nothing && Q == last
                g = [sum(Q[j+1, i+1] * alpha^i for i in 0:n-1) for j in 0:best]
                g = [rem(c, L) for c in g]
                if verify_factor(W, g, which, v, L, minorsT)
                    println(io, "  exact factor for ", which, ": degree ", best, " after ", good, " good primes (",
                            nbits(mod), "-bit modulus); max coefficient height ",
                            maximum(max(nbits(numerator(q)), nbits(denominator(q))) for q in Q), " bits")
                    return g
                end
            end
            last = Q
        end
    end
    error("no exact factor found for $which within $maxprimes primes (degree $best)")
end

# exact verification: g monic, g | W, g | guard (or g | all seven cofactors)
function verify_factor(W, g, which, v, L, minorsT)
    isone(g[end]) || return false
    _, R = divrem_K0(W, g, L)
    isz(R) || return false
    if which isa Vector
        return all(isz(divrem_K0(fibre(P, L), g, L)[2]) for P in which)
    elseif which == :x
        _, R = divrem_K0([zero(QA), one(QA)], g, L); return isz(R)
    elseif which == :v1 || which == :v5
        _, R = divrem_K0(fibre(v[which == :v1 ? 1 : 5], L), g, L); return isz(R)
    else
        vb = [trim(divrem_K0(fibre(v[i], L), g, L)[2]) for i in 1:5]
        mm(A, B) = trim(mulmod_K0(A, B, g, L))
        for T in minorsT
            mj = eval_terms(T, vb, mm, (A, B) -> trim(add_K0(A, B)), (c, Y) -> [c * y for y in Y], [one(QA)])
            mj = trim(divrem_K0([rem(c, L) for c in mj], g, L)[2])
            isz(mj) || return false
        end
        return true
    end
end

# ---------------------------------------------------------------- the place test
# W exact over K0; place (p, k0): k0 a simple root of Lbar mod p. Returns a NamedTuple.
function place_test(W, removed, v, L, p, k0, minorsT, D6T; interp = true)
    F = Nemo.Native.GF(p)
    Fx, x = polynomial_ring(F, "x")
    Ft, t = polynomial_ring(F, "t")
    Lc = [redq(F, coeff(L, i)) for i in 0:degree(L)]
    any(isnothing, Lc) && return (ok = false, why = "p divides a denominator of L")
    Lb = Ft(Lc)
    degree(Lb) != degree(L) && return (ok = false, why = "leading coefficient of L vanishes mod p")
    kk = F(k0)
    (!iszero(Lb(kk)) || iszero(derivative(Lb)(kk))) && return (ok = false, why = "k0 is not a simple root of L mod p")
    red(c) = (r = redQA(F, one(F), kk, c); r)
    Wc = [red(c) for c in W]
    any(isnothing, Wc) && return (ok = false, why = "p divides a denominator of W")
    for g in removed
        any(isnothing, [red(c) for c in g]) && return (ok = false, why = "p divides a denominator of a removed factor")
    end
    Wb = Fx(Wc)
    degree(Wb) != length(W) - 1 && return (ok = false, why = "degree drop of W at the place")
    vb = []
    for i in 1:5
        vc = [red(c) for c in v[i]]
        any(isnothing, vc) && return (ok = false, why = "p divides a denominator of v")
        push!(vb, Fx(vc))
    end
    # (1) discriminant reduced modulo Wbar, by evaluation in F_p[x]/(Wbar)
    vbm = [rem(f, Wb) for f in vb]
    mm(a, b) = mulmod(a, b, Wb)
    sc(c, y) = (q = redq(F, c); q === nothing && error("denominator"); q * y)
    ms = [rem(eval_terms(T, vbm, mm, +, sc, one(Fx)), Wb) for T in minorsT]
    as = [rem(Kend[i] * ms[i], Wb) for i in 1:7]
    Dm = rem(eval_terms(D6T, as, mm, +, sc, one(Fx)), Wb)
    g1 = gcd(Wb, Dm)
    # (2) as ChatGPT: the discriminant as a polynomial in x by interpolation at 481 points
    g2deg = -1; Ddeg = -1
    if interp
        xs = [F(i) for i in 0:480]
        ys = map(xs) do xv
            vals = [f(xv) for f in vb]
            m = [eval_terms(T, vals, *, +, sc, one(F)) for T in minorsT]
            a_ = [Kend[i] * m[i] for i in 1:7]
            eval_terms(D6T, a_, *, +, sc, one(F))
        end
        Dx = interpolate(Fx, xs, ys)
        Ddeg = degree(Dx)
        g2deg = degree(gcd(Wb, Dx))
        @assert iszero(rem(Dx - Dm, Wb)) "the two discriminant computations disagree modulo Wbar"
    end
    # control count as in the README: distinct residue roots of Wbar off the guards and off rank loss
    sq = divexact(Wb, gcd(Wb, derivative(Wb)))
    sqdeg = degree(sq)
    ctl = sq
    for G in (x, vb[1], vb[5])
        ctl = divexact(ctl, gcd(ctl, G))
    end
    rk = ctl
    for m in ms
        rk = gcd(rk, m)
    end
    ctl = divexact(ctl, rk)
    (ok = degree(g1) == 0, why = degree(g1) == 0 ? "gcd one" : "gcd degree $(degree(g1))",
     degW = degree(Wb), sqf = sqdeg, ctl = degree(ctl), g_interp = g2deg, Ddeg = Ddeg)
end
