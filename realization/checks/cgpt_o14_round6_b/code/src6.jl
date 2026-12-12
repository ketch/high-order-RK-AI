# Checker B, round 6: I-beta and II-alpha sources (own code), generic over commutative rings.
#
# Uses core.jl (our round-5 checker's independent implementation of the pairing B, K, D_z, the
# six-moment inverse, the scale polynomials P(c), Q(c), the reflected plane and the trace tau).
# The local rows j = 2..6 (derived symbolically in o14_round5_b/code/derive.py):
#   j(j-1) D T n_{j-2} + j (D s - (j+1)(D+T)) n_{j-1} + ((j+1)(j+2-s) - beta) n_j = 0,
# D = (1-y)/c normalized double node, T = (1-z)/c normalized simple node, m_j = c^j n_j.
# I-beta / II-alpha: the five high moments n_2..n_6 are fixed functions of the opening a [Q: bb/backward.py
# `high`, the opening formulas of Section 3]; rows 4,5,6 then determine T, s, beta; rows 3,2 give n_1, n_0.
include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "iibtest.jl"))

const Qa, qa = polynomial_ring(QQ, "a")

# high moments n_2..n_6 as primitive polynomials in a over Q (content removed, as in the source definition)
function high_Q(st)
    if st == "IIa"
        A = qa^3 * (6qa^2 - 15qa + 10)
        v = [j * (qa^(j - 1) - A) for j in 2:6]
    elseif st == "Ib"
        P = [one(Qa)]; W = [zero(Qa)]
        for j in 2:5
            push!(P, qa * P[end]); push!(W, qa * W[end] + j)
        end
        op(v) = 2v[5] - 6v[4] + 5v[3]          # 1-based: entries 4,3,2 of the 0-based list
        v = [P[k] * op(W) - W[k] * op(P) for k in 1:5]
    else
        error("state")
    end
    g = reduce(gcd, v)
    return [divexact(x, g) for x in v], g
end

# evaluate a Q[a] polynomial at a ring element
function evalQa(h, x)
    R = parent(x); r = zero(R)
    for k in degree(h):-1:0
        r = r * x + toR(R, coeff(h, k))
    end
    r
end

# solve rows 4,5,6 for (T, s, beta) and rows 3,2 for n_1, n_0; all denominators must be units
function source6(st, av, Dv)
    R = parent(Dv)
    hq, _ = high_Q(st)
    n = Dict{Int,typeof(Dv)}()
    for j in 2:6
        n[j] = evalQa(hq[j-1], av)
    end
    # columns T, s, beta | constant
    rowsM = Matrix{typeof(Dv)}(undef, 3, 3); rhs = Vector{typeof(Dv)}(undef, 3)
    for (r, j) in enumerate(4:6)
        rowsM[r, 1] = j * (j - 1) * Dv * n[j-2] - j * (j + 1) * n[j-1]
        rowsM[r, 2] = j * Dv * n[j-1] - (j + 1) * n[j]
        rowsM[r, 3] = -n[j]
        rhs[r] = -(-j * (j + 1) * Dv * n[j-1] + (j + 1) * (j + 2) * n[j])
    end
    det3_(M) = M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) - M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
               M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])
    d = det3_(rowsM); idd = inv(d)
    sol = typeof(Dv)[]
    for k in 1:3
        Mk = copy(rowsM); Mk[:, k] = rhs
        push!(sol, det3_(Mk) * idd)
    end
    Tv, s, be = sol
    iDT = inv(Dv * Tv)
    for j in 3:-1:2
        rest = j * (Dv * s - (j + 1) * (Dv + Tv)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]
        n[j-2] = -rest * iDT * inv(R(j * (j - 1)))
    end
    # all six rows must hold (rows 4..6 by construction; check all)
    res = [rowres(j, Dv, Tv, s, be, n) for j in 2:6]
    all(iszero, res) || error("row residual nonzero")
    return Tv, s, be, n
end

# Euclid for the common scale root; every leading coefficient must be a unit (inv throws otherwise),
# the final linear remainder must divide its predecessor exactly (so the gcd is linear at every point).
function scale_root(P, Q)
    P = ptrim(P); Q = ptrim(Q)
    a, b = Q, P
    while length(b) > 2
        r = premd(a, b)
        while length(r) > 1 && iszero(r[end])
            pop!(r)
        end
        length(r) == 1 && iszero(r[1]) && error("scale gcd degree > 1 somewhere (zero remainder)")
        a, b = b, r
    end
    length(b) == 2 || error("gcd degree below one")
    inv(b[2])
    last = premd(a, b)
    all(iszero, last) || error("final linear remainder does not divide its predecessor")
    c = -b[1] * inv(b[2])
    iszero(pevalv(P, c)) && iszero(pevalv(Q, c)) || error("root check")
    return c
end

# ---------- opposite opening tests for I-beta and II-alpha (own formulation) ----------
# A state of type st at the opposite end has physical moments m_j = lam c^j n_j(a), j = 2..6, with the
# high moments n_j of high_Q(st) [Q]. Necessary condition: rank [m_2..m_6 ; c^j n_j(a)] <= 1 for some
# a, c != 0 over the algebraic closure. With m_2 m_3 != 0 and gcd(n_2, n_3) = 1 the solutions are the
# roots a of gcd(G_4, G_5, G_6), G_j = m_2 (m_3 n_2)^{j-2} n_j - m_j n_2 (m_2 n_3)^{j-2}, with
# n_2(a) n_3(a) != 0, and then c = m_3 n_2 / (m_2 n_3).
function opening_test(st, m)
    K = parent(m[1])
    Ka, xa = polynomial_ring(K, "x")
    hq, _ = high_Q(st)
    hn = [map_coefficients(z -> toR(K, z), h; parent = Ka) for h in hq]   # n_2..n_6 over K
    nn(j) = hn[j-1]
    gcd(nn(2), nn(3)) == one(Ka) || error("n_2, n_3 not coprime")
    (iszero(m[2]) || iszero(m[3])) && return (survives = missing, note = "m_2 m_3 = 0: not handled")
    G = zero(Ka)
    for j in 4:6
        Gj = m[2] * (m[3] * nn(2))^(j - 2) * nn(j) - m[j] * nn(2) * (m[2] * nn(3))^(j - 2)
        G = gcd(G, Gj)
    end
    iszero(G) && return (survives = true, note = "all G_j vanish identically")
    G = sat_remove(sat_remove(G, nn(2)), nn(3))
    return (survives = degree(G) > 0, deg_candidates = degree(G), G = G)
end

# planted control: moments of a genuine opening with random (a, c, lam); m_1 random
function opening_control(st, K, av, cv, lam, m1)
    hq, _ = high_Q(st)
    [m1; [lam * cv^j * evalQa(hq[j-1], av) for j in 2:6]]
end

# ---------- reading the round-5 integer source table (export.py layout) ----------
# forms: C, U/common, V/common, tn, td, moments n_1..n_6; each "count" then "i j num den" (a^i D^j);
# then 36 lines of the inverse pairing.
function read_table(path)
    lines = readlines(path); pos = 1
    forms = Vector{Vector{Tuple{Int,Int,BigInt,BigInt}}}()
    for k in 1:11
        cnt = parse(Int, strip(lines[pos])); pos += 1
        terms = Tuple{Int,Int,BigInt,BigInt}[]
        for _ in 1:cnt
            i, j, nu, de = split(lines[pos]); pos += 1
            push!(terms, (parse(Int, i), parse(Int, j), parse(BigInt, nu), parse(BigInt, de)))
        end
        push!(forms, terms)
    end
    Ipair = [Tuple(parse.(BigInt, split(lines[pos+k]))) for k in 0:35]
    pos += 36
    pos > length(lines) || all(isempty ∘ strip, lines[pos:end]) || error("trailing data in table")
    return forms, Ipair
end

# a form specialized at a = a0 (ring element of K), as a polynomial in D over K
function form_at_a(terms, a0, KD)
    K = base_ring(KD); x = gen(KD)
    r = zero(KD)
    for (i, j, nu, de) in terms
        r += (K(nu) * inv(K(de)) * a0^i) * x^j
    end
    r
end
