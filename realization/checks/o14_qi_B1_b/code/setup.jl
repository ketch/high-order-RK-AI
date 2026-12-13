# Check B of task B1 (o14_qi_B1_b): own II-beta source polynomials over Q[k, X, D, c] (Nemo).
# Definitions: cgpt/order14-24/README.md Secs. 1, 3, 9; interior/README.md (opening equations);
# bb/README.md ("Moments of the scalar identity"), bb/first-pivot-proof.md (normalization of E, P, Q, H).
# The local rows were re-derived from the polynomial identity in code/derive.py (logs/derive.log):
#   m_j(Eid) = c^j * row_j, j = 1..6, where Eid = (D_y + 1)(D_z f + s f) - beta f, y = 1 - cD, z = 1 - cT,
#   row_j = j(j-1) D T n_{j-2} + j (D s - (j+1)(D+T)) n_{j-1} + ((j+1)(j+2-s) - beta) n_j   (j = 2..6, n_0 = theta),
#   row_1 = D [c T Jf(1) + (s-2) theta + (1 - cT) f_1/56] - 2 T theta - (2(s-3) + beta) n_1.
# Opening (II-beta, ordinary chart): A_1 = 1, P_1 = 0, A_{j+1} = X A_j, P_{j+1} = X P_j + F_j,
#   F_j = k^j - k^3 (6k^2 - 15k + 10), e = A(J^2 q), p = P(J^2 q), q = t(t-1)(t-1/2)(t-k), n = p A - e P,
#   divided by its content k(k-1) (derive.log).
using Nemo

const QR, (kk, XX, DD, cc) = polynomial_ring(QQ, ["k", "X", "D", "c"])

# six-moment data (derive.log): theta = sum w0_j m_j, Jf(1) = sum wJ_j m_j, f_1 = sum wf1_j m_j
const W0 = QQ.([54, -675, 3300, -7425, 7722, -3003])
const WJ = QQ.([1512, -25200, 138600, -332640, 360360, -144144])
const WF1 = QQ.([-3024, 75600, -554400, 1663200, -2162160, 1009008])
const KAPPA = QQ(1, 56)

det3(M) = M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) - M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
          M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])

# content of p with respect to the variables in `vars` (indices): gcd of its coefficients as a polynomial in them
function content_wrt(p, vars)
    terms = Dict{Vector{Int},typeof(p)}()
    g = gens(parent(p))
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        key = ex[vars]
        e2 = copy(ex); e2[vars] .= 0
        terms[key] = get(terms, key, zero(p)) + cf * prod(g[i]^e2[i] for i in eachindex(g))
    end
    reduce(gcd, values(terms); init = zero(p))
end

function opening_moments(k, X)
    Rg = parent(k)
    phi = 6 * k^2 - 15 * k + 10
    F = [k^j - k^3 * phi for j in 1:5]
    A = [one(Rg)]; P = [zero(Rg)]
    for j in 1:5
        push!(A, X * A[j]); push!(P, X * P[j] + F[j])
    end
    # J^2 q, q = t(t-1)(t-1/2)(t-k) = t^4 - (3/2 + k) t^3 + (1/2 + 3k/2) t^2 - (k/2) t
    qc = Dict(4 => one(Rg), 3 => -(QQ(3, 2) + k), 2 => QQ(1, 2) + QQ(3, 2) * k, 1 => -k * QQ(1, 2))
    J2 = Dict(i + 2 => qc[i] * QQ(1, (i + 1) * (i + 2)) for i in 1:4)     # coefficient of t^(i+2)
    e = sum(J2[j] * A[j] for j in 3:6)
    p = sum(J2[j] * P[j] for j in 3:6)
    n = [p * A[j] - e * P[j] for j in 1:6]
    return n, e, p, F
end

function build_source()
    k, X, D, c = kk, XX, DD, cc
    nraw, e, p, F = opening_moments(k, X)
    gn = reduce(gcd, nraw)
    n = [divexact(x, gn) for x in nraw]
    # rows 4,5,6 in (T, s, beta, 1)
    M = Matrix{typeof(k)}(undef, 3, 4)
    for (r, j) in enumerate(4:6)
        M[r, 1] = j * (j - 1) * D * n[j-2] - j * (j + 1) * n[j-1]      # coefficient of T
        M[r, 2] = j * D * n[j-1] - (j + 1) * n[j]                       # s
        M[r, 3] = -n[j]                                                 # beta
        M[r, 4] = j * (j - 1) * 0 + (-j * (j + 1) * D * n[j-1] + (j + 1) * (j + 2) * n[j])   # constant
    end
    # signed cofactor (kernel) vector v_i = (-1)^(i+1) det(M without column i); M v = 0
    cof = [(-1)^(i + 1) * det3(M[:, setdiff(1:4, i)]) for i in 1:4]
    gcof = reduce(gcd, cof)
    t, s0, b0, u = [divexact(x, gcof) for x in cof]
    # sanity: M * (t, s0, b0, u) = 0
    for r in 1:3
        iszero(M[r, 1] * t + M[r, 2] * s0 + M[r, 3] * b0 + M[r, 4] * u) || error("cofactor check")
    end
    # row 3 times u: 6 D T n1 + 3 (D s - 4 (D + T)) n2 + (4(5 - s) - beta) n3, with T = t/u etc.
    E3 = 6 * D * t * n[1] + 3 * (D * s0 - 4 * (D * u + t)) * n[2] + (20 * u - 4 * s0 - b0) * n[3]
    gE = content_wrt(E3, [3])
    E = divexact(E3, gE)
    # row 2 times u: V theta - N0 with V = 2 D t
    V = 2 * D * t
    N0 = 2 * (3 * (D * u + t) - D * s0) * n[1] + (b0 - 3 * (4 * u - s0)) * n[2]
    N = [V * n[j] for j in 1:6]
    P = sum(W0[j] * c^j * N[j] for j in 1:6) - N0
    Jf1 = sum(WJ[j] * c^j * N[j] for j in 1:6)
    f1 = sum(WF1[j] * c^j * N[j] for j in 1:6)
    Q = D * (c * t * Jf1 + (s0 - 2 * u) * N0 + (u - c * t) * KAPPA * f1) - 2 * t * N0 - (2 * (s0 - 3 * u) + b0) * N[1]
    delta = 6 * k * X^2 - 15 * k * X + 10 * k - 4 * X^3 + 9 * X^2 - 5 * X
    return (n = n, gn = gn, nraw = nraw, e = e, p = p, F = F, M = M, t = t, s0 = s0, b0 = b0, u = u, gcof = gcof,
            E3 = E3, gE = gE, E = E, V = V, N0 = N0, N = N, P = P, Q = Q, delta = delta)
end

# the 4 x 4 augmented matrix of rows 3..6 in (T, s, beta, 1) (row 3 first)
function rows3to6(n, D)
    M = Matrix{typeof(D)}(undef, 4, 4)
    for (r, j) in enumerate(3:6)
        M[r, 1] = j * (j - 1) * D * n[j-2] - j * (j + 1) * n[j-1]
        M[r, 2] = j * D * n[j-1] - (j + 1) * n[j]
        M[r, 3] = -n[j]
        M[r, 4] = -j * (j + 1) * D * n[j-1] + (j + 1) * (j + 2) * n[j]
    end
    M
end

totdeg_kX(p) = maximum((ex[1] + ex[2] for ex in exponent_vectors(p)); init = -1)
degs(p) = [degree(p, i) for i in 1:4]
