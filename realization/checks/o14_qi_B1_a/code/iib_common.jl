# Check A, task B1: own construction of the II-beta source equations (Nemo / FLINT through Julia).
# Formulas re-derived in derive.py from the definitions (B pairing, D_z, K, opening rows of interior/README.md).
# Rows j = 3..6 of the scalar recurrence in the columns (T, s, beta, 1); raw cofactors (t, s0, b0, u) of rows
# 4, 5, 6 with (T, s, beta) = (t, s0, b0)/u; row 2 gives n0; P = theta reconstruction, Q = row 1 (times 56 u).
using Nemo

const THW  = [54, -675, 3300, -7425, 7722, -3003]                       # theta = sum THW[j] m_j
const JF1W = [1512, -25200, 138600, -332640, 360360, -144144]           # Jf(1) = sum JF1W[j] m_j
const F1W  = [-3024, 75600, -554400, 1663200, -2162160, 1009008]        # f'(0) = sum F1W[j] m_j

rat(R, a, b) = R isa Field ? R(a)*inv(R(b)) : R(QQ(a, b))

# II-beta opening moments n_1..n_6 for a chart: [u:v] given; F_j = k^j - k^3(6k^2-15k+10);
# A_1 = 1, P_1 = 0, A_{j+1} = x A_j, P_{j+1} = x P_j + F_j.
function opening_rows(k, x)
    F = [k^j - k^3*(6k^2 - 15k + 10) for j in 1:6]
    A = [one(k)]; P = [zero(k)]
    for j in 1:5
        push!(A, x*A[j]); push!(P, x*P[j] + F[j])
    end
    # J^2 q4 with q4 = t(t-1)(t-1/2)(t-k) = t^4 - (k+3/2) t^3 + (3k/2+1/2) t^2 - (k/2) t
    R = parent(k)
    q = [-rat(R, 1, 2)*k, rat(R, 1, 2)*(3k + 1), -(k + rat(R, 3, 2)), one(k)]   # coefficients of t^1..t^4
    J2 = [zero(k), zero(k)]                                 # t^1, t^2 coefficients of J^2 q4 vanish
    for i in 1:4
        push!(J2, q[i]*rat(R, 1, (i + 1)*(i + 2)))          # t^(i+2)
    end
    e = sum(A[m]*J2[m] for m in 3:6)
    p = sum(P[m]*J2[m] for m in 3:6)
    return A, P, e, p, F
end

function ordinary_moments(k, x)
    A, P, e, p, F = opening_rows(k, x)
    return [p*A[j] - e*P[j] for j in 1:6], e, p
end

# 4 x 4 matrix of rows j = 3..6, columns (T, s, beta, 1)
function rows36(n, D)
    M = Vector{Vector{typeof(D)}}()
    for j in 3:6
        L = j*((j - 1)*D*n[j - 2] - (j + 1)*n[j - 1])
        Mj = j*D*n[j - 1] - (j + 1)*n[j]
        push!(M, [L, Mj, -n[j], (j + 1)*((j + 2)*n[j] - j*D*n[j - 1])])
    end
    return M
end

det3(a, b, c) = a[1]*(b[2]*c[3] - b[3]*c[2]) - a[2]*(b[1]*c[3] - b[3]*c[1]) + a[3]*(b[1]*c[2] - b[2]*c[1])

# signed cofactors of a 3 x 4 matrix (rows r1, r2, r3): kernel vector v with r_i . v = 0
function cofactors3(r1, r2, r3)
    cols(r, i) = [r[j] for j in 1:4 if j != i]
    return [(-1)^(i + 1)*det3(cols(r1, i), cols(r2, i), cols(r3, i)) for i in 1:4]
end

function det4(M)
    # Laplace along the first row
    s = zero(M[1][1])
    for i in 1:4
        minor = [[M[r][j] for j in 1:4 if j != i] for r in 2:4]
        s += (-1)^(i + 1)*M[1][i]*det3(minor[1], minor[2], minor[3])
    end
    return s
end

# all 3 x 3 minors of a 4 x 4 matrix
function minors3(M)
    out = typeof(M[1][1])[]
    for rs in ((1,2,3),(1,2,4),(1,3,4),(2,3,4)), cs in ((1,2,3),(1,2,4),(1,3,4),(2,3,4))
        push!(out, det3([M[rs[1]][c] for c in cs], [M[rs[2]][c] for c in cs], [M[rs[3]][c] for c in cs]))
    end
    return out
end

# Homogeneous moment vector (N0, N1..N6) = 2 D t (n0, n1..n6) with n0 from row 2
function Nvector(n, D, t, s0, b0, u)
    N0 = 2*(3*(D*u + t) - D*s0)*n[1] + (b0 - 3*(4u - s0))*n[2]
    return [N0; [2*D*t*n[j] for j in 1:6]]
end

# Scale polynomials as coefficient vectors in c (index i <-> c^(i-1)).
# P: theta reconstruction minus n0 (degree 6); Q: 56 u (row 1) (degree 7).
function scale_polys(N, D, t, s0, b0, u)
    z = zero(N[1])
    P = [-N[1]; [THW[j]*N[j + 1] for j in 1:6]]
    Q = [z for _ in 1:8]
    Q[1] = 56*((D*(s0 - 2u) - 2t)*N[1] - (2*(s0 - 3u) + b0)*N[2])
    for j in 1:6
        # c^(j+1): 56 D t Jf1_j N_j - D t F1W_j N_j ; c^j: D u F1W_j N_j
        Q[j + 2] += D*t*(56*JF1W[j] - F1W[j])*N[j + 1]
        Q[j + 1] += D*u*F1W[j]*N[j + 1]
    end
    return P, Q
end

# formal Sylvester resultant of coefficient vectors (ascending powers), formal degrees length-1
function sylvester_res(p::Vector{T}, q::Vector{T}) where T
    m = length(p) - 1; n = length(q) - 1
    R = parent(p[1])
    S = zero_matrix(R, m + n, m + n)
    for i in 1:n, j in 0:m
        S[i, i + j] = p[m + 1 - j]
    end
    for i in 1:m, j in 0:n
        S[n + i, i + j] = q[n + 1 - j]
    end
    return det(S)
end
