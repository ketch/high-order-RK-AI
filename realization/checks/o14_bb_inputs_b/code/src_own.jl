# Checker B (o14_bb_inputs_b): own source equations for the I-beta and II-alpha sources, generic over a field
# containing the opening parameter a0, plus the homogeneous (division-free) reflected trace.
#
# Definitions (cgpt/order14-24/README.md Sections 1, 3, 9; bb/README.md "Moments of the scalar identity"):
#   B(t^i, t^k) = i! k!/(i+k+1)!,  K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7, kappa = 1/56,
#   D_z v = (t - z) v' + z v'(0) K',  m_j(f) = B(Jf, t^j) = c^j n_j  (c = physical opening scale),
#   D = (1-y)/c, T = (1-z)/c normalized double / simple nodes, local identity (D_y + 1)(D_z f + s f) = beta f.
# Rows j = 2..6 of the local identity (derived and checked in realization/checks/o14_round5_b/code/derive.py):
#   j(j-1) D T n_{j-2} + j (D s - (j+1)(D+T)) n_{j-1} + ((j+1)(j+2-s) - beta) n_j = 0,
# row 1:  D [c T Jf(1) + (s-2) n_0 + (1 - cT) kappa f_1] - 2 T n_0 - (2(s-3) + beta) n_1 = 0.
# High moments n_2..n_6 of the stage-nine row: derived here from the opening data of README Section 3 [Q]:
#   I:  F(h) = h'(1) + d h'(0);  II: F(h) = h(k) - a h(1), a = k^3 (6k^2 - 15k + 10);
#   alpha: N(J h) = lam F(h) (h in V_5);  beta: N((t - x) h) = lam F(h), N(J^2 q) = 0, q = t^2 (t-1)^2 (opening I).
# I-beta: a = x (opening I, beta);  II-alpha: a = k (opening II, alpha).
using Nemo

const KC = [0, 1, -27, 225, -825, 1485, -1287, 429]          # K, degree 0..7
const KPC = [k * KC[k+1] for k in 1:7]                        # K', degree 0..6
Bm(i, k) = QQ(factorial(big(i)) * factorial(big(k)) // factorial(big(i + k + 1)))
# rational constant q as an element of the parent of x (number field, residue ring, finite field, ...)
_conv(P::AbsSimpleNumField, q::QQFieldElem) = P(q)
_conv(P, q::QQFieldElem) = P(numerator(q)) * inv(P(denominator(q)))
cq(x, q::QQFieldElem) = _conv(parent(x), q)

function moment_data()
    M = matrix(QQ, 6, 6, [QQ(factorial(big(i)) * factorial(big(j)) // factorial(big(i + j + 2))) for j in 1:6, i in 1:6])
    Mi = inv(M)
    w0 = [sum(QQ(1 // ((i + 1) * (i + 2))) * Mi[i, j] for i in 1:6) for j in 1:6]   # m_0 = sum_j w0_j m_j
    wJ = [sum(QQ(1 // (i + 1)) * Mi[i, j] for i in 1:6) for j in 1:6]               # Jf(1)
    wf1 = [Mi[1, j] for j in 1:6]                                                    # f_1
    return M, Mi, w0, wJ, wf1
end

# ---- high moments from the opening data, at a0 in QQ, by a kernel computation (own derivation) ----
# t-polynomials over QQ as coefficient vectors (index = degree+1)
function qpoly_integrate(p)   # J: integral from 0
    r = [QQ(0) for _ in 1:length(p)+1]
    for i in 1:length(p)
        r[i+1] = p[i] // i
    end
    r
end
function high_moments(st, a0::QQFieldElem)
    # unknowns: v_1..v_6 (N(t^j)), lam, and for I-beta the free d; equations linear in these
    rows = Vector{Vector{QQFieldElem}}()
    if st == "IIa"
        k = a0; A = k^3 * (6k^2 - 15k + 10)
        for i in 1:5      # h = t^i: N(J t^i) = N(t^{i+1})/(i+1);  F(t^i) = k^i - A
            r = [QQ(0) for _ in 1:7]
            r[i+1] = QQ(1, i + 1); r[7] = -(k^i - A)
            push!(rows, r)
        end
    elseif st == "Ib"
        x = a0
        for i in 2:5      # h = t^i (i >= 2, so h'(0) = 0): N(t^{i+1}) - x N(t^i) = lam * i
            r = [QQ(0) for _ in 1:7]
            r[i+1] = QQ(1); r[i] = -x; r[7] = -QQ(i)
            push!(rows, r)
        end
        # h = t: v_2 - x v_1 = lam (1 + d) involves the free d and v_1: it does not restrict v_2..v_6, lam.
        q = [QQ(0), QQ(0), QQ(1), QQ(-2), QQ(1)]           # t^2 (t-1)^2
        J2q = qpoly_integrate(qpoly_integrate(q))           # degree 6
        r = [QQ(0) for _ in 1:7]
        for j in 1:6
            r[j] = J2q[j+1]
        end
        push!(rows, r)
    else
        error("state")
    end
    # restrict to the unknowns v_2..v_6, lam (columns 2..7); v_1 does not occur
    all(iszero(r[1]) for r in rows) || error("v_1 occurs")
    Mx = matrix(QQ, length(rows), 6, [rows[i][j+1] for i in 1:length(rows), j in 1:6])
    nr, N = nullspace(Mx)
    nr == 1 || error("high-moment kernel of dimension $nr at a0 = $a0")
    v = [N[j, 1] for j in 1:5]       # v_2..v_6
    all(iszero, v) && error("zero high-moment tuple at a0 = $a0")
    return v
end

# ---- the source at fixed a0, as rational functions of D ----
# returns T, s, beta, n (Dict 0..6) in Frac(QQ[D]) and the cleared scale polynomials P, Q in QQ[D][c]
function source_ratfun(st, a0, R, Dx; hv = nothing)
    F = fraction_field(R)
    hv === nothing && (hv = high_moments(st, a0))
    n = Dict{Int,Any}()
    for j in 2:6
        n[j] = F(hv[j-1])
    end
    D = F(Dx)
    # rows 4,5,6 in the unknowns (T, s, beta) | constant
    Mrow = Matrix{Any}(undef, 3, 3); rhs = Vector{Any}(undef, 3)
    for (r, j) in enumerate(4:6)
        Mrow[r, 1] = j * (j - 1) * D * n[j-2] - j * (j + 1) * n[j-1]
        Mrow[r, 2] = j * D * n[j-1] - (j + 1) * n[j]
        Mrow[r, 3] = -n[j]
        rhs[r] = j * (j + 1) * D * n[j-1] - (j + 1) * (j + 2) * n[j]
    end
    det3(M) = M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) - M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
              M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])
    d3 = det3(Mrow)
    iszero(d3) && error("rows 4..6 singular identically")
    sol = []
    for k in 1:3
        Mk = copy(Mrow); Mk[:, k] = rhs
        push!(sol, det3(Mk) // d3)
    end
    T, s, be = sol
    for j in 3:-1:2
        rest = j * (D * s - (j + 1) * (D + T)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]
        n[j-2] = -rest // (j * (j - 1) * D * T)
    end
    for j in 2:6
        res = j * (j - 1) * D * T * n[j-2] + j * (D * s - (j + 1) * (D + T)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]
        iszero(res) || error("row $j residual")
    end
    md = moment_data(); _, _, w0, wJ, wf1 = md
    Pc = [zero(F) for _ in 0:6]; Qc = [zero(F) for _ in 0:7]
    Pc[1] = -n[0]
    for j in 1:6
        Pc[j+1] += cq(D, w0[j]) * n[j]
    end
    kap = cq(D, QQ(1, 56))
    for j in 1:6
        Jj = cq(D, wJ[j]) * n[j]; Fj = cq(D, wf1[j]) * n[j]
        Qc[j+2] += D * T * Jj
        Qc[j+1] += D * kap * Fj
        Qc[j+2] -= D * T * kap * Fj
    end
    Qc[1] += D * (s - 2) * n[0] - 2 * T * n[0] - (2 * (s - 3) + be) * n[1]
    # clear denominators (multiply by the lcm of all denominators: a nonzero element of QQ[D])
    function clear(v)
        l = reduce(lcm, [denominator(x) for x in v])
        return [numerator(x * l) for x in v], l
    end
    Pn, lP = clear(Pc); Qn, lQ = clear(Qc)
    return (T = T, s = s, be = be, n = n, d3 = d3, P = Pn, Q = Qn, lP = lP, lQ = lQ, hv = hv)
end

# first subresultant of P (deg 6), Q (deg 7) as polynomials in c with coefficients in a ring:
# S_1(c) = S10 + S11 c, by the determinantal formula (rows c^i P, i = 0..5, c^i Q, i = 0..4; columns c^11..c^0)
function first_subresultant(P, Q, R)
    m = length(P) - 1; nq = length(Q) - 1
    (m == 6 && nq == 7) || error("formal degrees")
    nrow = (nq - 1) + (m - 1)    # 11
    ncol = m + nq - 1            # 12 columns: powers 11..0
    A = zero_matrix(R, nrow, ncol)
    r = 0
    for i in (nq-2):-1:0
        r += 1
        for k in 0:m
            pw = i + k
            A[r, ncol-pw] = P[k+1]
        end
    end
    for i in (m-2):-1:0
        r += 1
        for k in 0:nq
            pw = i + k
            A[r, ncol-pw] = Q[k+1]
        end
    end
    lead = A[:, 1:(ncol-2)]       # columns for powers 11..2 (10 columns)
    S11 = det(hcat(lead, A[:, ncol-1:ncol-1]))
    S10 = det(hcat(lead, A[:, ncol:ncol]))
    return S10, S11
end

# ---- t-polynomials over a ring (vectors of length 8, degree 0..7) ----
zpoly(R) = [zero(R) for _ in 0:7]
function pderiv(v)
    w = zpoly(parent(v[1]))
    for i in 1:7
        w[i] = i * v[i+1]
    end
    w
end
function pJ(v)
    w = zpoly(parent(v[1]))
    iszero(v[8]) || error("pJ: degree 7 input")
    for i in 0:6
        w[i+2] = v[i+1] * cq(v[i+1], QQ(1, i + 1))
    end
    w
end
function tmul(a)
    w = zpoly(parent(a[1]))
    iszero(a[8]) || error("tmul overflow")
    for i in 0:6
        w[i+2] = a[i+1]
    end
    w
end
padd(a, b) = [a[i] + b[i] for i in 1:8]
psub(a, b) = [a[i] - b[i] for i in 1:8]
pscal(x, a) = [x * a[i] for i in 1:8]
# homogeneous D-operator:  zd * D_{zn/zd} v = (zd t - zn) v' + zn v'(0) K'
function Dop_h(zn, zd, v)
    w = zpoly(parent(v[1])); dv = pderiv(v)
    for i in 0:6
        w[i+2] += zd * dv[i+1]
        w[i+1] -= zn * dv[i+1]
        w[i+1] += zn * dv[1] * KPC[i+1]
    end
    w
end
function Bpair(a, b)
    # sum_k b_k * (sum_i a_i B(t^i, t^k)): 8 ring multiplications, the rest are rational scalings
    r = zero(parent(a[1]))
    for k in 0:7
        iszero(b[k+1]) && continue
        w = zero(r)
        for i in 0:7
            iszero(a[i+1]) && continue
            w += a[i+1] * cq(r, Bm(i, k))
        end
        r += w * b[k+1]
    end
    r
end
function Bmono(a, k)
    r = zero(parent(a[1]))
    for i in 0:7
        iszero(a[i+1]) && continue
        r += a[i+1] * cq(r, Bm(i, k))
    end
    r
end

det2(M) = M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1]
function det4(M)   # cofactor expansion along the first row (division-free)
    r = zero(M[1, 1])
    for j in 1:4
        cols = [c for c in 1:4 if c != j]
        sub = M[2:4, cols]
        d3 = sub[1, 1] * (sub[2, 2] * sub[3, 3] - sub[2, 3] * sub[3, 2]) - sub[1, 2] * (sub[2, 1] * sub[3, 3] - sub[2, 3] * sub[3, 1]) +
             sub[1, 3] * (sub[2, 1] * sub[3, 2] - sub[2, 2] * sub[3, 1])
        r += (isodd(j) ? 1 : -1) * M[1, j] * d3
    end
    r
end

# Division-free reflected trace for the source plane <f, v> (f, v t-polynomials over a commutative ring).
# Kernel vectors of the four rows B(f,.), B(v,.), B(Jf,.), B(Jv,.) on V_6 by Cramer on the pivot columns pc,
# with Delta at the free column fr[e].  Returns tau = taun / taud with taud = d^4 Delta^2, d = det H, and the
# membership residuals (must all vanish), plus the quantities that must be units.
function trace_h(f, v, pc, fr)
    R = parent(f[1])
    rows = [f, v, pJ(f), pJ(v)]
    Mrow = [Bmono(rows[r], k) for r in 1:4, k in 1:6]
    A = Mrow[:, pc]
    # adjugate of the 4x4 pivot block (cofactors by 3x3 determinants), Delta = first row of A times first column of adj
    det3m(S) = S[1, 1] * (S[2, 2] * S[3, 3] - S[2, 3] * S[3, 2]) - S[1, 2] * (S[2, 1] * S[3, 3] - S[2, 3] * S[3, 1]) +
               S[1, 3] * (S[2, 1] * S[3, 2] - S[2, 2] * S[3, 1])
    adj = Matrix{typeof(f[1])}(undef, 4, 4)
    for i in 1:4, j in 1:4
        rr = [r for r in 1:4 if r != j]; cc = [c for c in 1:4 if c != i]
        adj[i, j] = (iseven(i + j) ? 1 : -1) * det3m(A[rr, cc])
    end
    Delta = sum(A[1, k] * adj[k, 1] for k in 1:4)
    # (correctness of adj and Delta is implied by the kernel check below: A adj b + Delta M[:, fr] = 0 needs Delta = det A)
    g = Vector{Vector{typeof(f[1])}}(undef, 2)
    for e in 1:2
        b = [-Mrow[r, fr[e]] for r in 1:4]
        w = zpoly(R)
        for (ii, k) in enumerate(pc)
            w[k+1] = sum(adj[ii, r] * b[r] for r in 1:4)     # Cramer numerator: Delta * x_k
        end
        w[fr[e]+1] = Delta
        g[e] = w
    end
    # kernel check: B(row, g_e) = 0
    kerres = [sum(Mrow[r, k] * g[e][k+1] for k in 1:6) for r in 1:4, e in 1:2]
    all(iszero, kerres) || error("kernel vectors fail")
    kap = cq(f[1], QQ(1, 56))
    src = [f, v]
    Hm = Matrix{typeof(f[1])}(undef, 2, 2); Tm = similar(Hm)
    for i in 1:2, k in 1:2
        dg = pderiv(g[i])
        Hm[i, k] = Bpair(dg, src[k]) - kap * dg[1] * src[k][2]
        Tm[i, k] = Bpair(tmul(dg), src[k])
    end
    d = det2(Hm)
    adjH = [Hm[2, 2] -Hm[1, 2]; -Hm[2, 1] Hm[1, 1]]
    Ls = Tm * adjH                     # L = Ls / d
    Ss = Matrix{typeof(f[1])}(undef, 2, 2)
    memb = Any[]
    for i in 1:2
        Lg = padd(pscal(Ls[i, 1], g[1]), pscal(Ls[i, 2], g[2]))
        dLg = pderiv(Lg)
        sg = psub(pscal(d, tmul(pderiv(g[i]))), dLg)      # d * S g_i
        for k in 0:6
            sg[k+1] += dLg[1] * KPC[k+1]
        end
        res = psub(pscal(Delta, sg), padd(pscal(sg[fr[1]+1], g[1]), pscal(sg[fr[2]+1], g[2])))
        append!(memb, res)
        Ss[i, 1] = sg[fr[1]+1]; Ss[i, 2] = sg[fr[2]+1]
        Ss[i, i] += d * Delta          # (S + I) = Ss / (d Delta)
    end
    LS = Ls * Ss
    trLS = LS[1, 1] + LS[2, 2]; trS = Ss[1, 1] + Ss[2, 2]
    Mt = [trLS-trS*Ls[1, 1] -trS*Ls[1, 2]; -trS*Ls[2, 1] trLS-trS*Ls[2, 2]]
    taun = det2(Mt)
    taud = d^4 * Delta^2
    return (taun = taun, taud = taud, d = d, Delta = Delta, memb = memb, Hm = Hm, Ls = Ls, Ss = Ss, g = g)
end
