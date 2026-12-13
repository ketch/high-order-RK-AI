# Check A, task B1: own implementation of the local one-end solution and of the opposite (reflected) plane test of
# bb/README.md ("The opposite test used below is coordinate independent"), over any exact field F (GF(p), number
# fields, Q).  Definitions: B(f, g) = int_0^1 f(t) g(1-t) dt (symmetric); V_6 = span(t, ..., t^6);
# f = sum f_i t^i with m_j(f) = B(Jf, t^j) = c^j n_j; u = D_z f + s f, z = 1 - cT;
# W' = annihilator of f, u, Jf, Ju in V_6; H(v,a) = B(v',a) - kappa v'(0) a'(0), T0(v,a) = B(t v', a), a = f, u;
# L = T0 H^{-1} (rows = basis of W'); S v = t v' - (Lv)' + (Lv)'(0) K'; require S W' in W' and
# det(tr(L(S+I)) I - tr(S+I) L) = 0.
include(joinpath(@__DIR__, "iib_common.jl"))

const KPOLY = [0, 1, -27, 225, -825, 1485, -1287, 429]          # K = sum KPOLY[i+1] t^i
const KAPPA = QQ(1, 56)
const PAIRM = matrix(QQ, 6, 6, [QQ(factorial(big(i))*factorial(big(j)), factorial(big(i + j + 2))) for i in 1:6 for j in 1:6])
const PAIRM_INVT = inv(transpose(PAIRM))                         # f = (M^T)^{-1} m

# polynomials in t as coefficient vectors (index 1 <-> t^0)
padd(a, b) = [ (i <= length(a) ? a[i] : zero(a[1])) + (i <= length(b) ? b[i] : zero(a[1])) for i in 1:max(length(a), length(b))]
pscale(a, x) = [x*v for v in a]
pder(a) = length(a) <= 1 ? [zero(a[1])] : [(i - 1)*a[i] for i in 2:length(a)]
pint(a) = [zero(a[1]); [a[i]*inv(parent(a[1])(i)) for i in 1:length(a)]]
pmult(a) = [zero(a[1]); a]                                    # t * a
function Bpair(a, b)
    F = parent(a[1]); s = zero(F)
    for i in 1:length(a), j in 1:length(b)
        (a[i] == 0 || b[j] == 0) && continue
        s += a[i]*b[j]*F(QQ(factorial(big(i - 1))*factorial(big(j - 1)), factorial(big(i + j - 1))))
    end
    return s
end

function fpoly(F, nF, c)
    m = [c^j*nF[j] for j in 1:6]
    f = [zero(F) for _ in 1:7]
    for i in 1:6
        f[i + 1] = sum(F(PAIRM_INVT[i, j])*m[j] for j in 1:6)
    end
    return f
end

# returns (status, tracedet) where status in ("rank", "detH", "membership", "ok")
function opposite_test(F, nF, c, T, s)
    f = fpoly(F, nF, c)
    z = one(F) - c*T
    Kp = pder([F(v) for v in KPOLY])
    fp = pder(f)
    u = padd(padd(pscale(fp, -z), pmult(fp)), pscale(Kp, z*fp[1]))
    u = padd(u, pscale(f, s))
    Jf = pint(f); Ju = pint(u)
    A = zero_matrix(F, 4, 6)
    for (r, a) in enumerate((f, u, Jf, Ju)), i in 1:6
        mono = [zero(F) for _ in 1:i + 1]; mono[i + 1] = one(F)
        A[r, i] = Bpair(mono, a)
    end
    rank(A) == 4 || return ("rank", zero(F))
    nul, K0 = nullspace(A)
    @assert nul == 2
    V = [[zero(F); [K0[i, col] for i in 1:6]] for col in 1:2]
    H = zero_matrix(F, 2, 2); T0 = zero_matrix(F, 2, 2)
    for i in 1:2, (aidx, a) in enumerate((f, u))
        vp = pder(V[i])
        H[i, aidx] = Bpair(vp, a) - F(KAPPA)*vp[1]*pder(a)[1]
        T0[i, aidx] = Bpair(pmult(vp), a)
    end
    det(H) == 0 && return ("detH", zero(F))
    L = T0*inv(H)
    Smat = zero_matrix(F, 2, 2)
    basis = zero_matrix(F, 2, 6)
    for i in 1:2, j in 1:6
        basis[i, j] = V[i][j + 1]
    end
    for i in 1:2
        w = padd(pscale(V[1], L[i, 1]), pscale(V[2], L[i, 2]))
        wp = pder(w)
        Sv = padd(padd(pmult(pder(V[i])), pscale(wp, -one(F))), pscale(Kp, wp[1]))
        Sv = vcat(Sv, [zero(F) for _ in 1:8 - length(Sv)])
        @assert Sv[1] == 0
        row = matrix(F, 1, 6, Sv[2:7])
        ok, sol = can_solve_with_solution(basis, row; side = :left)
        ok || return ("membership", zero(F))
        Smat[i, 1] = sol[1, 1]; Smat[i, 2] = sol[1, 2]
    end
    SI = Smat + identity_matrix(F, 2)
    M2 = tr(L*SI)*identity_matrix(F, 2) - tr(SI)*L
    return ("ok", det(M2))
end

# local one-end solution at a node D0 from the cofactors of rows (4,5,6) (pivot = 1) or another 3-row choice
function local_solution(F, nF, D0; omit = 1)
    M = rows36(nF, D0)
    rows = [M[i] for i in 1:4 if i != omit]
    v = cofactors3(rows...)
    v[4] == 0 && return nothing
    T = v[1]/v[4]; s = v[2]/v[4]; beta = v[3]/v[4]
    return (T, s, beta, v)
end

# scale polynomials over F at a local solution (normalized: u = 1, t = T, s0 = s, b0 = beta)
function scale_polys_at(F, nF, D0, T, s, beta)
    N = Nvector(nF, D0, T, s, beta, one(F))
    return scale_polys(N, D0, T, s, beta, one(F))
end
