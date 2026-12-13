# Own source equations and reflected trace for the B-B sources of order 14 / 24 stages.
# Generic over any Nemo field (QQ, GF(p), finite extension, number field, fraction field).
# Derivations: code/derive_rows.py (moment rows, theta/Jf(1)/f_1 weights, K, kappa).
# Conventions: polynomials in t as coefficient vectors v[1] = t^0, v[2] = t^1, ...
# B(t^i, t^j) = i! j! / (i+j+1)!; m_j(g) = B(Jg, t^j); physical moments m_j = c^j n_j;
# y = 1 - cD (double node), z = 1 - cT (simple node).
using Nemo

const W_THETA = [54, -675, 3300, -7425, 7722, -3003]
const W_JF1 = [1512, -25200, 138600, -332640, 360360, -144144]
const W_F1 = [-3024, 75600, -554400, 1663200, -2162160, 1009008]
const KPOLY = [0, 1, -27, 225, -825, 1485, -1287, 429]   # K, t^0..t^7

bpair(i, j) = factorial(big(i)) * factorial(big(j)) // factorial(big(i + j + 1))

# the moment rows j = 2..6 (normalized); n[k+1] = n_k
rowval(j, D, T, s, be, n) = j * (j - 1) * D * T * n[j - 1] + j * (D * s - (j + 1) * (D + T)) * n[j] +
                             ((j + 1) * (j + 2 - s) - be) * n[j + 1]

# finish a source: given D, T, s, beta and n_2..n_6 (in n[3..7]), solve row 3 for n_1, row 2 for theta
function finish_low!(n, D, T, s, be)
    F = parent(D)
    # row 3: 6 D T n1 + 3(Ds - 4(D+T)) n2 + (4(5-s) - be) n3 = 0
    n[2] = -(3 * (D * s - 4 * (D + T)) * n[3] + (4 * (5 - s) - be) * n[4]) // (6 * D * T)
    # row 2: 2 D T theta + 2(Ds - 3(D+T)) n1 + (3(4-s) - be) n2 = 0
    n[1] = -(2 * (D * s - 3 * (D + T)) * n[2] + (3 * (4 - s) - be) * n[3]) // (2 * D * T)
    return n
end

# I-alpha: n_j = j(j-1) for j = 3..6, n_2 = 2(1+d); rows 5, 6 give s, beta; row 4 gives d
function ia_source(D, T)
    F = parent(D)
    Aj(j) = D * T * (j - 2) * (j - 3) - (D + T) * (j + 1) * (j - 2) + (j + 1) * (j + 2)
    Bj(j) = D * (j - 2) - (j + 1)
    s = -(Aj(6) - Aj(5)) // (D - 1)
    be = Aj(5) + s * Bj(5)
    Q4 = Aj(4) + s * Bj(4) - be
    d = -Q4 // (2 * D * T)
    n = [zero(F) for _ in 1:7]
    n[3] = 2 * (1 + d); n[4] = F(6); n[5] = F(12); n[6] = F(20); n[7] = F(30)
    finish_low!(n, D, T, s, be)
    @assert all(iszero(rowval(j, D, T, s, be, n)) for j in 2:6)
    return s, be, n
end

# high moments n_2..n_6 of I-beta (a = X) and II-alpha (a = k), up to a common scale
function high_moments(state::Symbol, a)
    F = parent(a)
    n = [zero(F) for _ in 1:7]
    if state == :IIa
        A = a^3 * (6 * a^2 - 15 * a + 10)
        for j in 2:6
            n[j + 1] = j * (a^(j - 1) - A)
        end
    elseif state == :Ib
        P = Dict(2 => one(F)); W = Dict(2 => zero(F))
        for j in 2:5
            P[j + 1] = a * P[j]; W[j + 1] = a * W[j] + j
        end
        L(v) = 2 * v[6] - 6 * v[5] + 5 * v[4]
        LW = L(W); LP = L(P)
        for j in 2:6
            n[j + 1] = P[j] * LW - W[j] * LP
        end
    else
        error("state")
    end
    return n
end

# rows j = 4,5,6 as linear forms in (T, s, beta, 1)
function backward_matrix(D, n)
    rows = []
    for j in 4:6
        M = j * D * n[j] - (j + 1) * n[j + 1]
        push!(rows, [j * ((j - 1) * D * n[j - 1] - (j + 1) * n[j]), M, -n[j + 1], (j + 1) * (n[j + 1] - M)])
    end
    return rows
end

# signed 3x3 minors (cofactor vector) of a 3x4 matrix: v with rows * v = 0
function cofactor_vector(rows)
    F = parent(rows[1][1])
    M = matrix(F, 3, 4, [rows[i][k] for i in 1:3 for k in 1:4])
    v = [(-1)^(k - 1) * det(M[:, [l for l in 1:4 if l != k]]) for k in 1:4]
    return v   # (t, s0, b0, e) up to the sign convention; T = t/e etc.
end

# I-beta / II-alpha source on the backward chart at (a, D)
function bwd_source(state::Symbol, a, D)
    n = high_moments(state, a)
    rows = backward_matrix(D, n)
    v = cofactor_vector(rows)
    e = v[4]
    iszero(e) && error("e = 0 (rank drop or T at infinity)")
    T = v[1] // e; s = v[2] // e; be = v[3] // e
    finish_low!(n, D, T, s, be)
    @assert all(iszero(rowval(j, D, T, s, be, n)) for j in 2:6)
    return T, s, be, n, v
end

# scale polynomials P (c^0..c^6) and Q (c^0..c^7); row 1 divided by c
function scale_polys(D, T, s, be, n)
    F = parent(D)
    kap = F(1) // F(56)
    P = [zero(F) for _ in 1:7]
    P[1] = -n[1]
    for j in 1:6
        P[j + 1] = W_THETA[j] * n[j + 1]
    end
    Q = [zero(F) for _ in 1:8]
    Q[1] = D * (s - 2) * n[1] - 2 * T * n[1] - (2 * (s - 3) + be) * n[2]
    for j in 1:6
        Q[j + 1] += D * kap * W_F1[j] * n[j + 1]
        Q[j + 2] += D * T * W_JF1[j] * n[j + 1] - D * T * kap * W_F1[j] * n[j + 1]
    end
    return P, Q
end

# ---- polynomials in t (coefficient vectors) ----
padto(v, N, F) = [i <= length(v) ? v[i] : zero(F) for i in 1:N]
function pderiv(v)
    F = parent(v[1])
    length(v) <= 1 && return [zero(F)]
    return [(i - 1) * v[i] for i in 2:length(v)]
end
function pint(v)   # J: integration from 0
    F = parent(v[1])
    return vcat([zero(F)], [v[i] // (i) for i in 1:length(v)])
end
function pmult(v)  # multiplication by t
    F = parent(v[1])
    return vcat([zero(F)], v)
end
function padd(a, b)
    F = parent(a[1]); N = max(length(a), length(b))
    return padto(a, N, F) .+ padto(b, N, F)
end
pscale(x, v) = [x * w for w in v]
function B(f, g)
    F = parent(f[1])
    tot = zero(F)
    for i in 1:length(f), j in 1:length(g)
        (iszero(f[i]) || iszero(g[j])) && continue
        r = bpair(i - 1, j - 1)
        tot += f[i] * g[j] * F(numerator(r)) // F(denominator(r))
    end
    return tot
end
Kvec(F) = [F(x) for x in KPOLY]
function Dop(g, w)   # D_w g = (t - w) g' + w g'(0) K'
    F = parent(g[1])
    gp = pderiv(g)
    r = padd(pmult(gp), pscale(-w, gp))
    return padd(r, pscale(w * gp[1], pderiv(Kvec(F))))
end
mono(F, i) = [k == i + 1 ? one(F) : zero(F) for k in 1:(i + 1)]
trim0(v) = (w = copy(v); while length(w) > 1 && iszero(w[end]); pop!(w); end; w)
isz(v) = all(iszero, v)

# f in V_6 from physical moments m_1..m_6: solve sum_i f_i m_j(t^i) = m_j
const GMAT = [bpair(i + 1, j) // (i + 1) for i in 1:6, j in 1:6]   # m_j(t^i) = B(t^{i+1}/(i+1), t^j)
function recon_f(c, n)
    F = parent(c)
    G = matrix(F, 6, 6, [F(numerator(GMAT[i, j])) // F(denominator(GMAT[i, j])) for i in 1:6 for j in 1:6])
    m = matrix(F, 1, 6, [c^j * n[j + 1] for j in 1:6])
    fr = solve(G, m; side = :left)   # fr * G = m
    return vcat([zero(F)], [fr[1, i] for i in 1:6])
end

# all checks at one source point (D, T, c) with s, beta, n; returns (status, tau, details)
# status :ok when every denominator used is nonzero; :fail_* otherwise.
function trace_at(D, T, c, s, be, n; check_identity = true)
    F = parent(D)
    kap = F(1) // F(56)
    f = recon_f(c, n)
    y = 1 - c * D; z = 1 - c * T
    v = Dop(f, z)
    u = padd(v, pscale(s, f))
    if check_identity
        E = padd(padd(Dop(u, y), u), pscale(-be, f))
        isz(E) || return (:fail_identity, zero(F), nothing)
        # moments of f
        @assert all(B(pint(f), mono(F, j)) == c^j * n[j + 1] for j in 1:6)
    end
    iszero(f[2]) && return (:fail_f1, zero(F), nothing)
    iszero(u[2]) && return (:fail_u1, zero(F), nothing)
    # four rows: g -> B(g, f), B(g, u), B(g, Jf), B(g, Ju) on V_6 = span(t..t^6)
    targets = [f, u, pint(f), pint(u)]
    Mr = matrix(F, 4, 6, [B(mono(F, i), tg) for tg in targets for i in 1:6])
    rank(Mr) == 4 || return (:fail_rank4, zero(F), nothing)
    Kr = kernel(Mr; side = :right)      # 6 x 2
    size(Kr, 2) == 2 || return (:fail_kernel, zero(F), nothing)
    d = [vcat([zero(F)], [Kr[i, k] for i in 1:6]) for k in 1:2]
    a = [f, u]
    Kp = pderiv(Kvec(F))
    H = matrix(F, 2, 2, [B(pderiv(d[i]), a[j]) - kap * pderiv(d[i])[1] * pderiv(a[j])[1] for i in 1:2 for j in 1:2])
    T0 = matrix(F, 2, 2, [B(pmult(pderiv(d[i])), a[j]) for i in 1:2 for j in 1:2])
    iszero(det(H)) && return (:fail_detH, zero(F), nothing)
    L = T0 * inv(H)
    # S d_i = t d_i' - (L d_i)' + (L d_i)'(0) K', then M = S + I in the basis d
    Dm = matrix(F, 2, 7, [d[k][i] for k in 1:2 for i in 1:7])
    piv = nothing
    for i1 in 1:7, i2 in (i1 + 1):7
        if !iszero(det(Dm[:, [i1, i2]]))
            piv = (i1, i2); break
        end
    end
    Minv = inv(Dm[:, [piv[1], piv[2]]])
    Mrows = []
    member = true
    for i in 1:2
        Ld = padd(pscale(L[i, 1], d[1]), pscale(L[i, 2], d[2]))
        Ldp = pderiv(Ld)
        Sd = padd(padd(pmult(pderiv(d[i])), pscale(-1, Ldp)), pscale(Ldp[1], Kp))
        Sd = padd(Sd, d[i])                 # S + I
        Sd = padto(Sd, 7, F)
        length(trim0(Sd)) <= 7 || (member = false)
        coords = matrix(F, 1, 2, [Sd[piv[1]], Sd[piv[2]]]) * Minv
        resid = [Sd[k] - coords[1, 1] * d[1][k] - coords[1, 2] * d[2][k] for k in 1:7]
        isz(resid) || (member = false)
        push!(Mrows, [coords[1, 1], coords[1, 2]])
    end
    M = matrix(F, 2, 2, [Mrows[1][1], Mrows[1][2], Mrows[2][1], Mrows[2][2]])
    I2 = identity_matrix(F, 2)
    tau = det(tr(L * M) * I2 - tr(M) * L)
    return (member ? :ok : :fail_member, tau, (L = L, M = M, H = H, f = f, u = u, d = d, z = z, y = y))
end
