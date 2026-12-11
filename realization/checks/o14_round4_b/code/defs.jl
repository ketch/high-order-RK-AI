# Independent definitions (checker B) for the order-14 / 24-stage A2 cuts.
# Written from the formulas in cgpt/order14-24/round3.md, round4.md,
# interior/README.md ("Lf, Lxf, ..., J^3 f") and interior/end_checks/README.md
# (prefix invariant).  No code from cgpt/ is imported.
#
# Conventions.
#   Shapes f = sum_{i=1..5} f_i t^i, g = sum_j g_j t'^j  (t' = 1-t).
#   Pairing B(t^a, t'^b) = a! b!/(a+b+1)!  (= int_0^1 t^a (1-t)^b dt).
#   Eight central forms: B(Op f, g) = 0 for Op in
#     (t-w), (t-w)t, (t-w)J, (t-w)t^2, (t-w)tJ, J^2, tJ^2, J^3,
#   with J t^i = t^{i+1}/(i+1).
#   Moments S_i(sh, c) = B(t^i, (t'-c) sh), i=1..7; I_L uses (g, c=1-w), I_R uses (f, c=w).
#   Quartic cut Q(f,g,w) of round3.md with m_i = S_{i+3}(g,1-w)/((i+2)(i+3)), a_i = f_{i+1}.
#   Prefix invariant I(S) = Res_{7,12}(F,B) / (Res_{3,3}(D,E)^3 J4^15).

Bp(a, b) = factorial(big(a)) * factorial(big(b)) // factorial(big(a + b + 1))

# Each form k as a pair (C0, C1) of 5x5 rational matrices, entry [i,j] = coefficient of f_i g_j,
# form = C0 + w*C1.
function central_forms()
    C = [(zeros(Rational{BigInt}, 5, 5), zeros(Rational{BigInt}, 5, 5)) for _ in 1:8]
    for i in 1:5, j in 1:5
        # (t-w) t^i -> B(i+1,j) - w B(i,j)
        vals = [
            (Bp(i + 1, j), -Bp(i, j)),
            (Bp(i + 2, j), -Bp(i + 1, j)),
            (Bp(i + 2, j) // (i + 1), -Bp(i + 1, j) // (i + 1)),
            (Bp(i + 3, j), -Bp(i + 2, j)),
            (Bp(i + 3, j) // (i + 1), -Bp(i + 2, j) // (i + 1)),
            (Bp(i + 2, j) // ((i + 1) * (i + 2)), big(0) // 1),
            (Bp(i + 3, j) // ((i + 1) * (i + 2)), big(0) // 1),
            (Bp(i + 3, j) // ((i + 1) * (i + 2) * (i + 3)), big(0) // 1),
        ]
        for k in 1:8
            C[k][1][i, j] = vals[k][1]
            C[k][2][i, j] = vals[k][2]
        end
    end
    # scale each form to primitive integers (scaling does not change the zero set)
    out = Vector{Tuple{Matrix{BigInt},Matrix{BigInt}}}()
    for (A0, A1) in C
        den = lcm([denominator(x) for x in vcat(vec(A0), vec(A1))])
        I0 = BigInt.(A0 .* den); I1 = BigInt.(A1 .* den)
        g = gcd(vcat(vec(I0), vec(I1)))
        push!(out, (I0 .÷ g, I1 .÷ g))
    end
    return out
end

# moment coefficient tables: S_i(sh,c) = sum_j sh_j (Mup[i,j] - c*Mlo[i,j])
const MUP = [Bp(i, j + 1) for i in 1:7, j in 1:5]
const MLO = [Bp(i, j) for i in 1:7, j in 1:5]

# generic over element type; conv converts a Rational{BigInt} into the ring
function moments(sh, c, conv)
    [sum(sh[j] * (conv(MUP[i, j]) - c * conv(MLO[i, j])) for j in 1:5) for i in 1:7]
end

function det4(M)
    # Laplace expansion, division free
    function det3(a, b, c, d, e, f, g, h, i)
        a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    end
    s = zero(M[1, 1])
    for c in 1:4
        cols = [x for x in 1:4 if x != c]
        m = det3(M[2, cols[1]], M[2, cols[2]], M[2, cols[3]],
                 M[3, cols[1]], M[3, cols[2]], M[3, cols[3]],
                 M[4, cols[1]], M[4, cols[2]], M[4, cols[3]])
        s += (isodd(c) ? 1 : -1) * M[1, c] * m
    end
    s
end

# Quartic cut Q(f,g,w): f, g length-5 vectors (index 1..5), w ring element
function quartic_cut(f, g, w, conv)
    S = moments(g, 1 - w, conv)              # S_i = B(t^i,(t'-(1-w))g)
    m = [S[i + 3] * conv(1 // ((i + 2) * (i + 3))) for i in 0:4]   # m_0..m_4
    a = [f[i + 1] for i in 0:4]              # a_0..a_4
    b = -sum(a[i+1] * m[i+2] for i in 0:3)
    d = -a[5] * sum(a[i+1] * m[i+3] for i in 0:2) - a[4] * b
    M = [m[1] m[2] m[3] a[5]*m[4];
         m[2] m[3] m[4] a[5]*m[5];
         m[3] m[4] m[5] b;
         a[5]*m[4] a[5]*m[5] b d]
    return det4(M), sum(a[i] * m[i] for i in 1:5)   # (Q, residual of S(J^2 f)=0)
end

# ---- univariate polynomial helpers over a field/ring element type (coefficient vectors, ascending)
padd(a, b) = (n = max(length(a), length(b)); [ (i <= length(a) ? a[i] : zero(a[1])) + (i <= length(b) ? b[i] : zero(b[1])) for i in 1:n])
psub(a, b) = padd(a, [-x for x in b])
function pmul(a, b)
    r = [zero(a[1]) for _ in 1:(length(a) + length(b) - 1)]
    for i in eachindex(a), j in eachindex(b)
        r[i + j - 1] += a[i] * b[j]
    end
    r
end
pscale(a, c) = [x * c for x in a]

# Sylvester determinant with prescribed (formal) degrees: p of degree <= m (length m+1), q of degree <= n.
function sylvester_matrix(p, m, q, n)
    z = zero(p[1])
    pp = [i <= length(p) ? p[i] : z for i in 1:(m + 1)]
    qq = [i <= length(q) ? q[i] : z for i in 1:(n + 1)]
    N = m + n
    S = [z for _ in 1:N, _ in 1:N]
    for r in 1:n            # n shifted copies of p (descending coefficients)
        for k in 0:m
            S[r, r + k] = pp[m + 1 - k]
        end
    end
    for r in 1:m
        for k in 0:n
            S[n + r, r + k] = qq[n + 1 - k]
        end
    end
    S
end

# Gaussian elimination determinant over a field
function det_field(A)
    A = copy(A); n = size(A, 1); d = one(A[1, 1])
    for c in 1:n
        piv = findfirst(r -> !iszero(A[r, c]), c:n)
        piv === nothing && return zero(d)
        piv += c - 1
        if piv != c
            A[c, :], A[piv, :] = A[piv, :], A[c, :]
            d = -d
        end
        d *= A[c, c]
        iv = inv(A[c, c])
        for r in (c + 1):n
            iszero(A[r, c]) && continue
            fct = A[r, c] * iv
            for k in c:n
                A[r, k] -= fct * A[c, k]
            end
        end
    end
    d
end

# The three polynomial parts of the prefix invariant: Res(F,B) (7,12), Res(D,E) (3,3), J4.
# S: vector S_1..S_7 of ring elements.  Polynomials in G are coefficient vectors.
function prefix_parts(S, conv, detf)
    z = zero(S[1]); o = one(S[1])
    # H_j = S_{j+1} - G S_j  as polynomial [S_{j+1}, -S_j], j=1..6
    H = [[S[j + 1], -S[j]] for j in 1:6]
    # 3x4 Hankel (H_{1+i+j}), i=0..2, j=0..3 ; cofactor vector P_k (k=0..3) = (-1)^k det(minor without col k)
    rows = [[H[1 + i + j] for j in 0:3] for i in 0:2]
    function det3p(M)  # 3x3 of polynomials
        t1 = pmul(M[1][1], psub(pmul(M[2][2], M[3][3]), pmul(M[2][3], M[3][2])))
        t2 = pmul(M[1][2], psub(pmul(M[2][1], M[3][3]), pmul(M[2][3], M[3][1])))
        t3 = pmul(M[1][3], psub(pmul(M[2][1], M[3][2]), pmul(M[2][2], M[3][1])))
        padd(psub(t1, t2), t3)
    end
    P = Vector{Vector{typeof(z)}}()
    for k in 0:3
        cols = [c for c in 0:3 if c != k]
        M = [[rows[i][c + 1] for c in cols] for i in 1:3]
        d = det3p(M)
        push!(P, isodd(k) ? [-x for x in d] : d)
    end
    # D = 2 sum_k P_k S_{k+4}/((k+3)(k+4)),  E = sum_k P_k S_{k+3}/((k+2)(k+3))
    # U = 2 sum_k P_k H_{k+3}/(k+3),         V = sum_k P_k H_{k+2}/(k+2)
    D = [z]; E = [z]; U = [z]; V = [z]
    for k in 0:3
        D = padd(D, pscale(P[k + 1], S[k + 4] * conv(2 // ((k + 3) * (k + 4)))))
        E = padd(E, pscale(P[k + 1], S[k + 3] * conv(1 // ((k + 2) * (k + 3)))))
        U = padd(U, pmul(P[k + 1], pscale(H[k + 3], conv(2 // (k + 3)))))
        V = padd(V, pmul(P[k + 1], pscale(H[k + 2], conv(1 // (k + 2)))))
    end
    F = psub(pmul(D, V), pmul(E, U))
    # B = sum_i P_i D^i E^{3-i}
    Dp = [[o], D, pmul(D, D), pmul(pmul(D, D), D)]
    Ep = [[o], E, pmul(E, E), pmul(pmul(E, E), E)]
    Bq = [z]
    for i in 0:3
        Bq = padd(Bq, pmul(P[i + 1], pmul(Dp[i + 1], Ep[4 - i])))
    end
    RFB = detf(sylvester_matrix(F, 7, Bq, 12))
    RDE = detf(sylvester_matrix(D, 3, E, 3))
    J4 = detf([S[1 + i + j] for i in 0:3, j in 0:3])
    return RFB, RDE, J4, (length(F), length(Bq), length(D), length(E))
end
