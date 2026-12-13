# Q18 (check D_b): branch-2 (A1, neither endpoint) one-end test at a residue shape, order 14 / 24 stages.
# Own code; definitions from cgpt/order14-24/README.md Sections 1, 6, 7 and interior/README.md "Branch 2"
# (see NOTES.md, Section 2, for the derivation of every equation used).
#
# Shape f: normalized quintic, coefficients f_1..f_5 of t^1..t^5, over a finite field K (a residue field).
#   Q(f) = [f, t f, t^2 f, J f, t J f, J^2 f] (7 x 6), M_j = (-1)^(j-1) det(Q without coefficient row j),
#   Phi(c) = sum_j K_j M_j c^(j-1),  K = (1, -27, 225, -825, 1485, -1287, 429).
# Branch 2: the physical scale c is a repeated root: Phi(c) = Phi'(c) = 0, c != 0.
# Opposite end: psi_j = M_j c^(j-1) (j = 1..6), u = G^{-1} psi (G_ij = B(x^i, x'^j), i,j = 1..6) is the reflected
# sextic; u_1 = -56 (6 Phi - c Phi') = 0, and the opposite quintic is g = du/dx' (g_i = (i+1) u_(i+1)), in the
# reflected physical time of the opposite end. Partner (this end, physical): fp_i = c^(5-i) f_i.
# Eight opposite prefixes (op in I, II; lev in alpha, beta; flag in F2, F4) on v = g with unknown physical opening
# nodes c', Y', X' of the opposite end, each a point of P^1:
#   q = t^2 (t-c')^2 (I),  t (t-c')(t-c'/2)(t-Y') (II);  h = J q (alpha), (t - X') q (beta);
#   pi : V_6 -> V_6 / <v, t v, J v>;
#   (R)  rank [pi h, pi t h, pi J h (, pi J^2 q in beta)] <= 2   (all 3x3 minors);
#   (F4) pi J h = 0;   (F2) pi h, pi t h dependent (2x2 minors) and B(J^2 h, J fp) = 0;
#   (S7) in II: (c'^5 v(Y') - Y'^3 (6 Y'^2 - 15 Y' c' + 10 c'^2) v(c')) / (c' Y' (Y' - c')) = 0.
# "strong" mode adds: all 6x6 minors of [v, t v, J v, h, t h, J h (, J^2 q)] (rows t^1..t^6), the pairing in F4,
# J^2 h in Q(v) (det of the 7x7 matrix [Q(v), J^2 h]).
# Every equation is multihomogeneous with the natural (prescribed) multidegree in the binary node coordinates,
# so a characteristic-zero projective solution reduces to a residue projective solution (NOTES.md Section 2).
using Nemo, Groebner

const KC = [1, -27, 225, -825, 1485, -1287, 429]
Bm(i, j) = QQ(factorial(ZZ(i)) * factorial(ZZ(j)), factorial(ZZ(i + j + 1)))
const GRAM = matrix(QQ, [Bm(i, j) for i in 1:6, j in 1:6])
const GINVQ = inv(GRAM)
@assert all(isone(denominator(GINVQ[i, j])) for i in 1:6, j in 1:6)
const GINV = [numerator(GINVQ[i, j]) for i in 1:6, j in 1:6]
@assert [GINV[1, j] for j in 1:6] == [-56 * (7 - j) * KC[j] for j in 1:6]

ivK(K, n) = inv(K(n))
qL(K, x::QQFieldElem) = K(numerator(x)) * inv(K(denominator(x)))

function Qmat(f)
    K = parent(f[1])
    Q = zero_matrix(K, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * ivK(K, j + 1); Q[j+2, 5] = f[j] * ivK(K, j + 1)
        Q[j+2, 6] = f[j] * ivK(K, (j + 1) * (j + 2))
    end
    Q
end
function delrow(Q, r)
    rows = [i for i in 1:nrows(Q) if i != r]
    matrix(base_ring(Q), [Q[i, j] for i in rows, j in 1:ncols(Q)])
end
signedM(f) = (Q = Qmat(f); [(-1)^(j - 1) * det(delrow(Q, j)) for j in 1:7])

# roots in the algebraic closure of a univariate polynomial over a finite field: list of (field, root, multiplicity)
function roots_closure(P)
    out = []
    for (fac, e) in factor(P)
        degree(fac) == 0 && continue
        if degree(fac) == 1
            push!(out, (base_ring(parent(P)), -coeff(fac, 0) * inv(coeff(fac, 1)), e))
        else
            L, z = finite_field(fac, "z")
            push!(out, (L, z, e))
        end
    end
    out
end

# repeated unit scales: Phi_s = sum_{j=lo..hi} K_j M_j c^(j-lo), where lo/hi index the first/last coefficients that
# are nonzero in characteristic 0 (given by the caller; default 1/7). Requires M[lo], M[hi] != 0 here (units),
# so that every characteristic-zero root is a unit and reduces to a nonzero residue root of Phi_s.
# [P] Refinement (used from the second round of runs on): it suffices that the residue binary form Phi_s (degree
# hi - lo, homogeneous in [c0:c1]) has no repeated root at c = 0 or c = oo, i.e. not (M_lo = M_(lo+1) = 0) and not
# (M_hi = M_(hi-1) = 0) at the residue: a characteristic-zero repeated root reduces to a residue repeated root of the
# binary form (integral coefficients, nonzero reduction), which is then a unit. Units M_lo, M_hi imply this.
function repeated_scales(M; lo=1, hi=7)
    K = parent(M[1])
    b = [K(KC[j]) * M[j] for j in 1:7]
    all(iszero, b[lo:hi]) && return :outer_not_unit
    if hi > lo
        (iszero(b[lo]) && iszero(b[lo+1])) && return :outer_not_unit
        (iszero(b[hi]) && iszero(b[hi-1])) && return :outer_not_unit
    end
    Kc, c = polynomial_ring(K, "c"; cached=false)
    Phis = sum(b[j] * c^(j - lo) for j in lo:hi)
    g = gcd(Phis, derivative(Phis))
    degree(g) == 0 && return []
    out = [(L, r) for (L, r, e) in roots_closure(g)]
    @assert all(!iszero(r) for (L, r) in out)
    out
end

function opposite(f, M, c0)
    L = parent(c0)
    psi = [L(M[j]) * c0^(j - 1) for j in 1:6]
    u = [sum(L(GINV[k, j]) * psi[j] for j in 1:6) for k in 1:6]
    @assert iszero(u[1]) "u_1 != 0 at a repeated scale"
    g = [L(i + 1) * u[i+1] for i in 1:5]
    fp = [c0^(5 - i) * L(f[i]) for i in 1:5]
    # control: psi annihilates the physical Q(fp), and B(x^j, u) = psi_j
    Qp = Qmat(fp)
    for col in 1:6
        s = sum(Qp[i, col] * sum(qL(L, Bm(i, k)) * u[k] for k in 1:6) for i in 1:7)
        @assert iszero(s) "physical normal check failed"
    end
    return g, fp
end

# ---------------------------------------------------------------- prefix systems
# polynomials in t: Vector over a ring, index i <-> t^i (i = 1..8)
tpad(v, n=8) = vcat(v, [zero(parent(v[1])) for _ in 1:(n-length(v))])[1:n]
tmul(v) = vcat([zero(parent(v[1]))], v[1:end-1])                    # t * v (length kept, top must be zero)
function tJ(v)
    R = parent(v[1]); out = [zero(R) for _ in v]
    for i in 1:length(v)-1
        out[i+1] = v[i] * ivK(base_ring(R), i + 1)
    end
    @assert iszero(v[end])
    out
end
# multiply by (a1 t - a0) (binary node [a0:a1])
tlin(v, a0, a1) = (tv = tmul(v); [a1 * tv[i] - a0 * v[i] for i in 1:length(v)])

function prefix_system(v, fp, op::Symbol, lev::Symbol, flag::Symbol; strong=false, pairing=true)
    L = parent(v[1])
    names = ["c0", "c1"]
    op == :II && append!(names, ["y0", "y1"])
    lev == :beta && append!(names, ["x0", "x1"])
    P, xs = polynomial_ring(L, names; cached=false)
    c0, c1 = xs[1], xs[2]
    y0, y1 = op == :II ? (xs[3], xs[4]) : (zero(P), zero(P))
    x0, x1 = lev == :beta ? (xs[end-1], xs[end]) : (zero(P), zero(P))
    one_t = tpad([one(P)])                       # the polynomial t
    if op == :I
        q = tlin(tlin(tmul(one_t), c0, c1), c0, c1)                    # t^2 (c1 t - c0)^2
    else
        q = tlin(tlin(tlin(one_t, c0, c1), c0, 2 * c1), y0, y1)        # t (c1 t - c0)(2 c1 t - c0)(y1 t - y0)
    end
    h = lev == :alpha ? tJ(q) : tlin(q, x0, x1)
    @assert all(iszero, h[6:8])
    vP = tpad([P(x) for x in v]); fpP = tpad([P(x) for x in fp])
    cols = [vP, tmul(vP), tJ(vP)]
    # projection pi: pivot rows of the constant 6x3 matrix [v, tv, Jv] (rows t^1..t^6)
    V = matrix(L, [k == 1 ? (i <= 5 ? L(v[i]) : zero(L)) : k == 2 ? (2 <= i <= 6 ? L(v[i-1]) : zero(L)) :
                   (2 <= i <= 6 ? L(v[i-1]) * ivK(L, i) : zero(L)) for i in 1:6, k in 1:3])
    r, E = rref(transpose(V)); @assert r == 3 "v, tv, Jv dependent"
    piv = [findfirst(j -> !iszero(E[i, j]), 1:6) for i in 1:3]
    Vp = matrix(L, [V[piv[i], k] for i in 1:3, k in 1:3]); Vpi = inv(Vp)
    nonpiv = [i for i in 1:6 if !(i in piv)]
    function proj(x)
        @assert all(iszero, x[7:end])
        xp = [x[piv[i]] for i in 1:3]
        al = [sum(P(Vpi[k, i]) * xp[i] for i in 1:3) for k in 1:3]
        [x[i] - sum(P(V[i, k]) * al[k] for k in 1:3) for i in nonpiv]
    end
    th = tmul(h); Jh = tJ(h); J2h = tJ(Jh); J2q = tJ(tJ(q))
    pis = [proj(h), proj(th), proj(Jh)]
    lev == :beta && push!(pis, proj(J2q))
    eqs = typeof(c0)[]
    for S in [(1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)]
        maximum(S) <= length(pis) || continue
        push!(eqs, det(matrix(P, [pis[S[j]][i] for i in 1:3, j in 1:3])))
    end
    Jfp = tJ(fpP)
    pair = sum(J2h[i] * sum(P(qL(L, Bm(i, j))) * Jfp[j] for j in 1:8) for i in 1:8)
    if flag == :F4
        append!(eqs, pis[3])
        strong && pairing && push!(eqs, pair)
    else
        for (i, j) in [(1, 2), (1, 3), (2, 3)]
            push!(eqs, pis[1][i] * pis[2][j] - pis[1][j] * pis[2][i])
        end
        pairing && push!(eqs, pair)
    end
    if op == :II
        A2, (ca, ya) = polynomial_ring(L, ["c", "y"]; cached=false)
        vv(z) = sum(L(v[i]) * z^i for i in 1:5)
        N = ca^5 * vv(ya) - ya^3 * (6 * ya^2 - 15 * ya * ca + 10 * ca^2) * vv(ca)
        E7 = divexact(N, ca * ya * (ya - ca))
        @assert degree(E7, 1) <= 5 && degree(E7, 2) <= 3
        s7 = zero(P)
        for (cf, ex) in zip(coefficients(E7), exponent_vectors(E7))
            s7 += P(cf) * c0^ex[1] * c1^(5 - ex[1]) * y0^ex[2] * y1^(3 - ex[2])
        end
        push!(eqs, s7)
    end
    if strong
        allc = [vP, tmul(vP), tJ(vP), h, th, Jh]
        lev == :beta && push!(allc, J2q)
        for S in combinations_k(length(allc), 6)
            push!(eqs, det(matrix(P, [allc[S[j]][i] for i in 1:6, j in 1:6])))
        end
        Qv = [vP, tmul(vP), tmul(tmul(vP)), tJ(vP), tmul(tJ(vP)), tJ(tJ(vP)), J2h]
        push!(eqs, det(matrix(P, [Qv[j][i] for i in 1:7, j in 1:7])))
    end
    eqs = [e for e in eqs if !iszero(e)]
    return eqs, P, length(names) ÷ 2
end
combinations_k(n, k) = k == 0 ? [Int[]] : [vcat(c, [m]) for m in k:n for c in combinations_k(m - 1, k - 1)]

# projective emptiness on (P^1)^nn: every stratum (each node affine [a:1] or at infinity [1:0])
function projectively_empty(eqs, P, nn)
    L = base_ring(P)
    isempty(eqs) && return false
    for st in Iterators.product(fill((:aff, :inf), nn)...)
        free = [i for i in 1:nn if st[i] == :aff]
        Ra, za = polynomial_ring(L, isempty(free) ? ["dummy"] : ["z$i" for i in free]; cached=false)
        sub = elem_type(Ra)[]
        fi = 0
        for i in 1:nn
            if st[i] == :aff
                fi += 1; push!(sub, za[fi], one(Ra))
            else
                push!(sub, one(Ra), zero(Ra))
            end
        end
        es = [evaluate(e, sub) for e in eqs]
        es = [e for e in es if !iszero(e)]
        isempty(es) && return false                          # every point of this stratum is a solution
        any(e -> total_degree(e) == 0, es) && continue        # a nonzero constant: empty stratum
        G = groebner(es)
        (length(G) == 1 && total_degree(G[1]) == 0) || return false
    end
    return true
end

const EIGHT = [(op, lev, fl) for op in (:I, :II) for lev in (:alpha, :beta) for fl in (:F2, :F4)]

# all eight prefixes empty?  returns (allempty, list of passing prefixes)
function eight_prefixes(g, fp; strong=false, pairing=true)
    passing = []
    for (op, lev, fl) in EIGHT
        eqs, P, nn = prefix_system(g, fp, op, lev, fl; strong=strong, pairing=pairing)
        projectively_empty(eqs, P, nn) || push!(passing, (op, lev, fl))
    end
    return isempty(passing), passing
end

# full branch-2 residue test at a residue shape f (vector over K); lo/hi: characteristic-zero outer coefficients
# returns (:excluded, n) | (:outer_not_unit) | (:rankloss) | (:zero) | (:passes, details)
function br2_test(f; lo=1, hi=7, strong=false, M=nothing)
    all(iszero, f) && return (:zero,)
    M === nothing && (M = signedM(f))
    all(iszero, M) && return (:rankloss,)
    sc = repeated_scales(M; lo=lo, hi=hi)
    sc === :outer_not_unit && return (:outer_not_unit,)
    passes = []
    for (L, c0) in sc
        fL = [L(x) for x in f]; ML = [L(x) for x in M]
        g, fp = opposite(fL, ML, c0)
        ok, pas = eight_prefixes(g, fp; strong=strong)
        ok || push!(passes, (c0, pas))
    end
    isempty(passes) ? (:excluded, length(sc)) : (:passes, passes)
end
