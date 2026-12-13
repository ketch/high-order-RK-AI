# Checker B, order 14 / 24 stages, A2 one-end charts: modular engine (independent of cgpt/ code).
#
# Shape-level objects (all over a finite field K; f = projective quintic, coefficients of t^1..t^5):
#   Q(f) = [f, t f, t^2 f, J f, t J f, J^2 f] (7 x 6), M_j signed maximal minors, Phi(c) = sum K_j M_j c^(j-1);
#   node minors N(c,w): 5x5 minors of [(ct-w) f, t (ct-w) f, (ct-w) J f, J^2 f, K(ct)/c] (formal bidegree (9,3));
#   division D'(c,w) = utilde(1-w), utilde = u / x', u = Ginv * psi, psi_j = M_j c^(j-1) (formal bidegree (5,5)).
# Eliminants (vanish at every A2 one-end solution, see NOTES.md):
#   P1 = Res_c^(6,nH)(Phi, H), H = E0 E4^2 - E1 E3 E4 + E2 E3^2 (Cramer numerators, pivot row r deleted);
#   P2 = Res_c^(6,n2)(Phi, Res_w^(1,5)(c E3 + w E4, D')).
using Nemo

const KC = [1, -27, 225, -825, 1485, -1287, 429]
const GINV = [-336 7560 -50400 138600 -166320 72072;
              7560 -166320 1083600 -2910600 3409560 -1441440;
              -50400 1083600 -6904800 18156600 -20845440 8648640;
              138600 -2910600 18156600 -46846800 52889760 -21621600;
              -166320 3409560 -20845440 52889760 -58877280 23783760;
              72072 -1441440 8648640 -21621600 23783760 -9513504]

# ------------------------------------------------------------------ polynomials over Q in (a,b)
struct QP
    t::Vector{Tuple{Int,Int,BigInt,BigInt}}
end
QP(js::Vector) = QP(Tuple{Int,Int,BigInt,BigInt}[(Int(x[1]), Int(x[2]), parse(BigInt, x[3]), parse(BigInt, x[4])) for x in js])
degs(P::QP) = (maximum([x[1] for x in P.t]; init=-1), maximum([x[2] for x in P.t]; init=-1))

function coefK(K, n::BigInt, d::BigInt)
    dd = K(d)
    iszero(dd) && error("denominator divisible by p")
    return K(n) * inv(dd)
end

# evaluate at (a0, b0) in K (affine)
function evalQP(P::QP, a0, b0)
    K = parent(a0)
    s = zero(K)
    for (i, j, n, d) in P.t
        s += coefK(K, n, d) * a0^i * b0^j
    end
    s
end
# homogenized evaluation with formal degrees (Da, Db) at [a0:a1], [b0:b1]
function evalQPh(P::QP, a0, a1, b0, b1, Da, Db)
    K = parent(a0)
    s = zero(K)
    for (i, j, n, d) in P.t
        @assert i <= Da && j <= Db
        s += coefK(K, n, d) * a0^i * a1^(Da - i) * b0^j * b1^(Db - j)
    end
    s
end

# ------------------------------------------------------------------ shape level
iv(K::Field, n) = inv(K(n))
iv(K::Ring, n) = K(inv(base_ring(K)(n)))     # polynomial rings over a field (exact computations)

function Qmat(f::Vector{T}) where T
    K = parent(f[1])
    Q = zero_matrix(K, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * iv(K, j + 1); Q[j+2, 5] = f[j] * iv(K, j + 1)
        Q[j+2, 6] = f[j] * iv(K, (j + 1) * (j + 2))
    end
    Q
end

function delrow(Q, r)
    K = base_ring(Q)
    n = nrows(Q); m = ncols(Q)
    S = zero_matrix(K, n - 1, m)
    ii = 0
    for i in 1:n
        i == r && continue
        ii += 1
        for j in 1:m
            S[ii, j] = Q[i, j]
        end
    end
    S
end
function delrowcol(Q, r, c)
    K = base_ring(Q)
    n = nrows(Q); m = ncols(Q)
    S = zero_matrix(K, n - 1, m - 1)
    ii = 0
    for i in 1:n
        i == r && continue
        ii += 1; jj = 0
        for j in 1:m
            j == c && continue
            jj += 1
            S[ii, jj] = Q[i, j]
        end
    end
    S
end

signedM(Q) = [(-1)^(j - 1) * det(delrow(Q, j)) for j in 1:7]

function Phipoly(M, Kc)   # Kc: polynomial ring K[c]
    c = gen(Kc)
    sum(Kc(KC[j] * M[j]) * c^(j - 1) for j in 1:7)
end

# Cramer numerators E_0..E_5 as polynomials in c, pivot = delete coefficient row r
function cramerE(Q, r, Kc)
    K = base_ring(Q)
    c = gen(Kc)
    Qr = delrow(Q, r)
    rows = [j for j in 1:7 if j != r]
    E = [zero(Kc) for _ in 1:6]
    for i in 1:6, pos in 1:6
        cof = (-1)^(i + pos) * det(delrowcol(Qr, pos, i))
        iszero(cof) && continue
        j = rows[pos]
        E[i] += Kc(cof * KC[j]) * c^(j - 1)
    end
    E
end

# D'(c,w) as a vector of coefficients D'_m(c), m = 0..5 (in w)
function Dprime(M, Kc)
    K = base_ring(Kc); c = gen(Kc)
    psi = [Kc(M[j]) * c^(j - 1) for j in 1:6]
    u = [sum(Kc(K(GINV[k, j])) * psi[j] for j in 1:6) for k in 1:6]
    # sum_k u_k (1-w)^(k-1) = sum_k u_k sum_m binom(k-1,m) (-w)^m
    D = [zero(Kc) for _ in 0:5]
    for k in 1:6, m in 0:(k-1)
        D[m+1] += u[k] * K(binomial(k - 1, m) * (-1)^m)
    end
    D
end

# formal-degree resultant Res^(m,n)(F,G) (Sylvester convention, F first)
function fres(F, G, m::Int, n::Int)
    K = base_ring(parent(F))
    dF = degree(F); dG = degree(G)
    @assert dF <= m && dG <= n
    (iszero(F) || iszero(G)) && return zero(K)
    if dF == m
        return leading_coefficient(F)^(n - dG) * resultant(F, G)
    elseif dG == n
        s = isodd(m * n + n * dF) ? -one(K) : one(K)
        return s * leading_coefficient(G)^(m - dF) * resultant(F, G)
    else
        return zero(K)
    end
end

# eliminant values at a shape f (all in K). Returns (P1, P2) for the pivot row r.
function elim_values(f, r::Int)
    K = parent(f[1])
    Kc, c = polynomial_ring(K, "c"; cached=true)
    Q = Qmat(f)
    M = signedM(Q)
    Phi = Phipoly(M, Kc)
    E = cramerE(Q, r, Kc)
    nE = r == 7 ? 5 : 6
    H = E[1] * E[5]^2 - E[2] * E[4] * E[5] + E[3] * E[4]^2
    P1 = fres(Phi, H, 6, 3 * nE)
    D = Dprime(M, Kc)
    lin = sum(D[m+1] * (-c * E[4])^m * E[5]^(5 - m) for m in 0:5)
    P2 = fres(Phi, lin, 6, 5 + 5 * (nE + 1))
    return P1, P2
end

# ------------------------------------------------------------------ fiber check at a residue shape
# Returns (:excluded, info) if no (c,w) in P^1 x P^1 satisfies Phi = 0, all node minors = 0 and D' = 0;
# (:degenerate, reason) or (:candidates, list) otherwise.
function node_minors_w(f, c0, cinf::Bool)
    # 21 minors as polynomials in w (formal degree 3), at c = c0 (or the c-leading form if cinf)
    K = parent(f[1])
    Kw, w = polynomial_ring(K, "w"; cached=true)
    Jf = [f[j] * inv(K(j + 1)) for j in 1:5]          # coefficient of t^(j+1)
    J2f = [f[j] * inv(K((j + 1) * (j + 2))) for j in 1:5]
    colLf = [zero(Kw) for _ in 1:7]; colTLf = [zero(Kw) for _ in 1:7]; colLJ = [zero(Kw) for _ in 1:7]
    colJ2 = [zero(Kw) for _ in 1:7]; colK = [zero(Kw) for _ in 1:7]
    # (ct - w) g : coefficient of t^i is c g_{i-1} - w g_i ; at c = oo take the c-part only (leading form in c)
    vec(g, sh) = [ (i - sh >= 1 && i - sh <= 5) ? g[i-sh] : zero(K) for i in 1:7 ]   # g shifted by sh
    fv = vec(f, 0); tfv = vec(f, 1); Jv = [i >= 2 && i <= 6 ? Jf[i-1] : zero(K) for i in 1:7]
    for i in 1:7
        prev(v) = i >= 2 ? v[i-1] : zero(K)
        if cinf
            colLf[i] = Kw(prev(fv)); colTLf[i] = Kw(prev(tfv)); colLJ[i] = Kw(prev(Jv))
        else
            colLf[i] = c0 * prev(fv) - w * fv[i]
            colTLf[i] = c0 * prev(tfv) - w * tfv[i]
            colLJ[i] = c0 * prev(Jv) - w * Jv[i]
        end
        colJ2[i] = Kw(i >= 3 ? J2f[i-2] : zero(K))
        if cinf
            colK[i] = Kw(i == 7 ? K(KC[7]) : zero(K))
        else
            colK[i] = Kw(K(KC[i]) * c0^(i - 1))
        end
    end
    cols = [colLf, colTLf, colLJ, colJ2, colK]
    out = typeof(w)[]
    for rs in combinations7_5()
        A = [cols[j][rs[i]] for i in 1:5, j in 1:5]
        push!(out, det5(A))
    end
    return out, Kw
end
function combinations7_5()
    out = Vector{Vector{Int}}()
    for a in 1:7, b in a+1:7, c in b+1:7, d in c+1:7, e in d+1:7
        push!(out, [a, b, c, d, e])
    end
    out
end
function det5(A)   # Laplace/Leibniz-free: fraction-free elimination over K[w] via generic det
    R = parent(A[1, 1])
    det(matrix(R, A))
end

# D'(c0, w) as a polynomial in w (formal degree 5); cinf: leading form in c (formal degree 5)
function Dprime_w(M, c0, cinf::Bool, Kw)
    K = base_ring(Kw); w = gen(Kw)
    psi = cinf ? [j == 6 ? M[6] : zero(K) for j in 1:6] : [M[j] * c0^(j - 1) for j in 1:6]
    u = [sum(K(GINV[k, j]) * psi[j] for j in 1:6) for k in 1:6]
    sum(u[k] * (1 - w)^(k - 1) for k in 1:6)
end

# common roots in P^1 of binary forms given with formal degrees: returns (gcd of affine parts, infinity?)
function common_P1(polys::Vector, fdeg::Vector{Int})
    g = zero(parent(polys[1]))
    for P in polys
        g = gcd(g, P)
    end
    inf = all(degree(P) < d for (P, d) in zip(polys, fdeg))
    return g, inf
end

# all roots in the algebraic closure of an affine univariate polynomial: list of (field, root)
function all_roots(P)
    out = []
    for (fac, e) in factor(P)
        degree(fac) == 0 && continue
        if degree(fac) == 1
            push!(out, (base_ring(parent(P)), -coeff(fac, 0) * inv(coeff(fac, 1))))
        else
            L, z = finite_field(fac, "z")
            push!(out, (L, z))
        end
    end
    out
end

function fiber_check(f; verbose=false, Mgiven=nothing)
    # Mgiven: residue of the normalized normal (used at rank-loss points, where it is the first derivative
    # of M along the curve branch); otherwise M is computed from f.
    K = parent(f[1])
    all(iszero, f) && return (:degenerate, ["zero shape"])
    M = Mgiven === nothing ? signedM(Qmat(f)) : Mgiven
    all(iszero, M) && return (:degenerate, ["rank below six"])
    Kc, c = polynomial_ring(K, "c"; cached=true)
    Phi = Phipoly(M, Kc)
    cands = []
    degen = []
    croots = []
    for (L, z) in all_roots(Phi)
        push!(croots, (L, z, false))
    end
    if iszero(M[7])
        push!(croots, (K, zero(K), true))   # c = infinity
    end
    for (L, c0, cinf) in croots
        tag = cinf ? "c=oo" : string(c0)
        fL = [L(x) for x in f]
        ML = [L(x) for x in M]
        mins, Kw = node_minors_w(fL, L(c0), cinf)
        Dw = Dprime_w(ML, L(c0), cinf, Kw)
        if all(iszero, mins)
            push!(degen, (tag, "node minors vanish identically in w"))
            continue
        end
        g, winf = common_P1(mins, fill(3, length(mins)))
        if degree(g) >= 1
            if iszero(Dw)
                push!(degen, (tag, "division vanishes identically in w"))
                continue
            end
            h = gcd(g, Dw)
            degree(h) >= 1 && push!(cands, (tag, "affine w", h))
        end
        if winf && degree(Dw) < 5
            push!(cands, (tag, "w=oo", nothing))
        end
    end
    !isempty(degen) && return (:degenerate, degen, cands)
    isempty(cands) && return (:excluded, length(croots))
    return (:candidates, cands)
end
