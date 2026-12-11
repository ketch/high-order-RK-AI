# Check B, round 5: independent I-alpha source and reflected-trace computation.
# Core definitions (generic over any commutative ring with the needed inverses).
#
# Notation (README Sections 1, 3, 9; bb/README.md):
#   B(t^i, t^k) = i! k!/(i+k+1)!          (pairing, both arguments in their own time)
#   K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7,  kappa = B(K,1) = 1/56
#   D_z v = (t - z) v' + z v'(0) K'
#   m_j(f) = B(Jf, t^j);  normalized I-alpha moments n_j = m_j / c^j with
#   n_j = j(j-1) (j=3..6), n_2 = 2(1+d), n_1, n_0 = theta free
#   D = (1-y)/c (double node), T = (1-z)/c (simple node), u = D_z f + s f,
#   local scalar identity (D_y + 1) u = beta f.
using Nemo

const KC = [0, 1, -27, 225, -825, 1485, -1287, 429]          # K coefficients, degree 0..7
const KPC = [k * KC[k+1] for k in 1:7]                        # K' coefficients, degree 0..6

Bm(i, k) = factorial(big(i)) * factorial(big(k)) // factorial(big(i + k + 1))

# moment matrix M[j,i] = m_j(t^i) = i! j!/(i+j+2)!, j,i = 1..6
function moment_data()
    M = matrix(QQ, 6, 6, [QQ(factorial(big(i)) * factorial(big(j)) // factorial(big(i + j + 2))) for j in 1:6, i in 1:6])
    Mi = inv(M)
    w0 = [sum(QQ(1 // ((i + 1) * (i + 2))) * Mi[i, j] for i in 1:6) for j in 1:6]   # m_0 = sum w0_j m_j
    wJ = [sum(QQ(1 // (i + 1)) * Mi[i, j] for i in 1:6) for j in 1:6]               # Jf(1)
    wf1 = [Mi[1, j] for j in 1:6]                                                    # f_1
    return M, Mi, w0, wJ, wf1
end

# map rational to ring element
toR(R, q) = R(numerator(q)) * inv(R(denominator(q)))

# I-alpha source: given D, T (ring elements), return s, beta, n[0..6] (Dict)
function ia_source(Dv, Tv)
    R = parent(Dv)
    n = Dict{Int,typeof(Dv)}(3 => R(6), 4 => R(12), 5 => R(20), 6 => R(30))
    acoef(j) = j * Dv * n[j-1] - (j + 1) * n[j]
    bcoef(j) = -n[j]
    rcoef(j) = -(j * (j - 1) * Dv * Tv * n[j-2] - j * (j + 1) * (Dv + Tv) * n[j-1] + (j + 1) * (j + 2) * n[j])
    a5, b5, r5 = acoef(5), bcoef(5), rcoef(5)
    a6, b6, r6 = acoef(6), bcoef(6), rcoef(6)
    del = a5 * b6 - a6 * b5
    idel = inv(del)
    s = (r5 * b6 - r6 * b5) * idel
    be = (a5 * r6 - a6 * r5) * idel
    iDT = inv(Dv * Tv)
    # row j solved for n_{j-2}
    for j in 4:-1:2
        rest = j * (Dv * s - (j + 1) * (Dv + Tv)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]
        n[j-2] = -rest * iDT * inv(R(j * (j - 1)))
    end
    return s, be, n
end

# recurrence residual of row j (for checking)
rowres(j, Dv, Tv, s, be, n) = j * (j - 1) * Dv * Tv * n[j-2] + j * (Dv * s - (j + 1) * (Dv + Tv)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]

# scale polynomials P(c), Q(c) as coefficient vectors (index = power + 1)
function scale_polys(Dv, Tv, s, be, n, md)
    R = parent(Dv)
    _, _, w0, wJ, wf1 = md
    P = [zero(R) for _ in 0:6]
    P[1] = -n[0]
    for j in 1:6
        P[j+1] += toR(R, w0[j]) * n[j]
    end
    kap = inv(R(56))
    # Q = D*[c*T*Jf1(c) + (s-2) n0 + (1 - c T) kap f1(c)] - 2 T n0 - (2(s-3)+be) n1
    Q = [zero(R) for _ in 0:7]
    for j in 1:6
        Jj = toR(R, wJ[j]) * n[j]     # coefficient of c^j in Jf(1)
        Fj = toR(R, wf1[j]) * n[j]    # coefficient of c^j in f_1
        Q[j+2] += Dv * Tv * Jj
        Q[j+1] += Dv * kap * Fj
        Q[j+2] -= Dv * Tv * kap * Fj
    end
    Q[1] += Dv * (s - 2) * n[0] - 2 * Tv * n[0] - (2 * (s - 3) + be) * n[1]
    return P, Q
end

# polynomial helpers (coefficient vectors, index = degree + 1)
function ptrim(a)
    b = copy(a)
    while length(b) > 1 && iszero(b[end])
        pop!(b)
    end
    b
end
function pevalv(a, x)
    r = zero(x)
    for k in length(a):-1:1
        r = r * x + a[k]
    end
    r
end
# remainder of a by b, b with unit leading coefficient
function premd(a, b)
    a = copy(a)
    db = length(b) - 1
    il = inv(b[end])
    while length(a) - 1 >= db
        q = a[end] * il
        sh = length(a) - 1 - db
        for k in 0:db
            a[sh+k+1] -= q * b[k+1]
        end
        pop!(a)
    end
    a
end
# common root of P,Q via Euclid assuming every leading coefficient met is a unit and the gcd is linear
# trailing zero coefficients of a remainder are trimmed only if exactly zero (generic sample assumption)
function common_root(P, Q)
    a, b = Q, P
    while length(b) > 2
        r = premd(a, b)
        while length(r) > 1 && iszero(r[end])
            pop!(r)
        end
        a, b = b, r
    end
    length(b) == 2 || error("gcd degree below one")
    return -b[1] * inv(b[2])
end

# t-polynomials over the ring: vectors of length 8 (degree 0..7)
zpoly(R) = [zero(R) for _ in 0:7]
function pderiv(v)
    R = parent(v[1]); w = zpoly(R)
    for i in 1:7
        w[i] = i * v[i+1]
    end
    w
end
function pJ(v)   # integral from 0; input degree <= 6
    R = parent(v[1]); w = zpoly(R)
    for i in 0:6
        iszero(v[i+1]) && continue
        w[i+2] = v[i+1] * inv(R(i + 1))
    end
    iszero(v[8]) || error("pJ: degree 7 input")
    w
end
function Dop(lam, v)   # D_lam v = (t - lam) v' + lam v'(0) K'
    R = parent(v[1]); w = zpoly(R)
    dv = pderiv(v)
    for i in 0:6
        w[i+2] += dv[i+1]           # t v'
        w[i+1] -= lam * dv[i+1]     # -lam v'
        w[i+1] += lam * dv[1] * R(KPC[i+1])
    end
    w
end
function Bpair(a, b)   # B(a,b) for t-polys
    R = parent(a[1]); r = zero(R)
    for i in 0:7, k in 0:7
        (iszero(a[i+1]) || iszero(b[k+1])) && continue
        r += a[i+1] * b[k+1] * toR(R, QQ(Bm(i, k)))
    end
    r
end
function Bmono(a, k)   # B(a, t^k)
    R = parent(a[1]); r = zero(R)
    for i in 0:7
        iszero(a[i+1]) && continue
        r += a[i+1] * toR(R, QQ(Bm(i, k)))
    end
    r
end
padd(a, b) = [a[i] + b[i] for i in 1:8]
psub(a, b) = [a[i] - b[i] for i in 1:8]
pscal(x, a) = [x * a[i] for i in 1:8]
function tmul(a)   # t * a, degree <= 6 input
    R = parent(a[1]); w = zpoly(R)
    iszero(a[8]) || error("tmul overflow")
    for i in 0:6
        w[i+2] = a[i+1]
    end
    w
end

# f from normalized moments and scale: m_j = c^j n_j, f = M^{-1} m
function f_from(c, n, md)
    R = parent(c)
    _, Mi, _, _, _ = md
    m = [c^j * n[j] for j in 1:6]
    f = zpoly(R)
    for i in 1:6
        f[i+1] = sum(toR(R, Mi[i, j]) * m[j] for j in 1:6)
    end
    f
end

# small dense linear algebra over the ring (unit pivots required; pivoting by first unit found)
isunit_try(x) = try
    inv(x); true
catch
    false
end
function solve_lin(A::Matrix, Bm::Matrix)  # A n x n, Bm n x r
    n = size(A, 1); r = size(Bm, 2)
    A = copy(A); Bm = copy(Bm)
    for k in 1:n
        piv = findfirst(i -> isunit_try(A[i, k]), k:n)
        piv === nothing && error("no unit pivot")
        piv += k - 1
        if piv != k
            A[k, :], A[piv, :] = A[piv, :], A[k, :]
            Bm[k, :], Bm[piv, :] = Bm[piv, :], Bm[k, :]
        end
        il = inv(A[k, k])
        for i in 1:n
            i == k && continue
            fct = A[i, k] * il
            iszero(fct) && continue
            for j in k:n
                A[i, j] -= fct * A[k, j]
            end
            for j in 1:r
                Bm[i, j] -= fct * Bm[k, j]
            end
        end
    end
    X = similar(Bm)
    for i in 1:n, j in 1:r
        X[i, j] = Bm[i, j] * inv(A[i, i])
    end
    X
end

# reflected (opposite) plane and its operators for source data f, u.
# returns g1, g2 (t-polys), L, Sig (2x2), membership residual flag, tau
function opposite(f, u)
    R = parent(f[1])
    rows = [f, u, pJ(f), pJ(u)]
    Mrow = [Bmono(rows[r], k) for r in 1:4, k in 1:6]
    # kernel basis with identity on a pair of free columns (j1, j2); try pairs until the
    # complementary 4x4 block is invertible; if none, the four rows have rank < 4
    X = nothing; fr = (5, 6); pc = [1, 2, 3, 4]
    for (j1, j2) in [(5, 6), (4, 6), (4, 5), (3, 6), (3, 5), (3, 4), (2, 6), (2, 5), (2, 4), (2, 3), (1, 6), (1, 5), (1, 4), (1, 3), (1, 2)]
        pc = [k for k in 1:6 if k != j1 && k != j2]
        try
            X = solve_lin(Mrow[:, pc], -Mrow[:, [j1, j2]])
            fr = (j1, j2)
            break
        catch
        end
    end
    X === nothing && error("four-row rank below 4")
    g = Vector{Vector{typeof(f[1])}}(undef, 2)
    for e in 1:2
        v = zpoly(R)
        for (ii, k) in enumerate(pc)
            v[k+1] = X[ii, e]
        end
        v[fr[e]+1] = one(R)
        g[e] = v
    end
    kap = inv(R(56))
    src = [f, u]
    Hm = Matrix{typeof(f[1])}(undef, 2, 2); Tm = similar(Hm)
    for i in 1:2, k in 1:2
        dv = pderiv(g[i])
        Hm[i, k] = Bpair(dv, src[k]) - kap * dv[1] * src[k][2]
        Tm[i, k] = Bpair(tmul(dv), src[k])
    end
    dH = Hm[1, 1] * Hm[2, 2] - Hm[1, 2] * Hm[2, 1]
    iszero(dH) && error("H singular")
    idH = inv(dH)
    Hi = [Hm[2, 2]*idH -Hm[1, 2]*idH; -Hm[2, 1]*idH Hm[1, 1]*idH]
    L = Tm * Hi
    Sig = Matrix{typeof(f[1])}(undef, 2, 2)
    memb = true
    for i in 1:2
        Lg = padd(pscal(L[i, 1], g[1]), pscal(L[i, 2], g[2]))
        dLg = pderiv(Lg)
        Sg = tmul(pderiv(g[i]))
        Sg = psub(Sg, dLg)
        for k in 0:6
            Sg[k+1] += dLg[1] * R(KPC[k+1])
        end
        iszero(Sg[1]) || (memb = false)
        iszero(Sg[8]) || (memb = false)
        Sig[i, 1] = Sg[fr[1]+1]; Sig[i, 2] = Sg[fr[2]+1]
        res = psub(Sg, padd(pscal(Sig[i, 1], g[1]), pscal(Sig[i, 2], g[2])))
        all(iszero, res) || (memb = false)
        Sig[i, i] += one(R)
    end
    tt = Sig[1, 1] + Sig[2, 2]
    LS = L * Sig
    bb = LS[1, 1] + LS[2, 2]
    trL = L[1, 1] + L[2, 2]
    detL = L[1, 1] * L[2, 2] - L[1, 2] * L[2, 1]
    tau = bb^2 - bb * tt * trL + tt^2 * detL
    return (g = g, fr = fr, L = L, Sig = Sig, H = Hm, T0 = Tm, memb = memb, tau = tau, tt = tt, bb = bb, rows = Mrow)
end

# check the local scalar identity (D_y + 1)(D_z f + s f) = beta f directly on t-polys
function local_identity_residual(f, s, be, y, z)
    u = padd(Dop(z, f), pscal(s, f))
    E = psub(padd(Dop(y, u), u), pscal(be, f))
    return u, E
end
