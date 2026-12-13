# Own implementation (generic over a field F) of the one-end source point and the reflected-plane test of
# bb/README.md ("Moments of the scalar identity", last paragraph) and README Section 9:
#   f in V_6 with B(Jf, t^j) = c^j n_j (j = 1..6); u = D_z f + s f, z = 1 - cT, y = 1 - cD;
#   local identity residual Eid = (D_y + 1) u - beta f (must vanish on a source point);
#   W' = Ann_{V_6}(f, u, Jf, Ju) (must have dimension 2), H(g, a) = B(g', a) - kappa g'(0) a'(0),
#   T0(g, a) = B(t g', a) for g in W', a in {f, u}; L = T0 H^{-1} (row-basis convention);
#   S g = t g' - (Lg)' + (Lg)'(0) K' must lie in W' (membership); S' = S + I;
#   tau = det(tr(L S') I - tr(S') L) must vanish.
# A point is excluded if rank < 4, det H = 0, membership fails, or tau != 0.
using Nemo

const KCO = QQ.([0, 1, -27, 225, -825, 1485, -1287, 429])         # K, degrees 0..7
const KPCO = [i * KCO[i+1] for i in 1:7]                          # K', degrees 0..6
const BMAT = [QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 1))) for i in 0:9, j in 0:9]
const MOM = matrix(QQ, 6, 6, [QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 2))) for j in 1:6, i in 1:6])
const MOMINV = inv(MOM)

fq(F, q::QQFieldElem) = F(numerator(q)) * inv(F(denominator(q)))
zp(F) = [zero(F) for _ in 0:9]                     # t-polynomials, degrees 0..9
pder(v) = (F = parent(v[1]); w = zp(F); for i in 1:9; w[i] = i * v[i+1]; end; w)
pint(v) = (F = parent(v[1]); w = zp(F); iszero(v[10]) || error("pint"); for i in 0:8; w[i+2] = v[i+1] * fq(F, QQ(1, i + 1)); end; w)
ptim(v) = (F = parent(v[1]); w = zp(F); iszero(v[10]) || error("ptim"); for i in 0:8; w[i+2] = v[i+1]; end; w)
padd(a, b) = a .+ b
pscl(x, a) = [x * y for y in a]
function Bp(a, b)
    F = parent(a[1]); r = zero(F)
    for i in 0:9, j in 0:9
        (iszero(a[i+1]) || iszero(b[j+1])) && continue
        r += a[i+1] * b[j+1] * fq(F, BMAT[i+1, j+1])
    end
    r
end
Bmon(a, j) = (F = parent(a[1]); sum(a[i+1] * fq(F, BMAT[i+1, j+1]) for i in 0:9))
function Dop(lam, v)
    F = parent(v[1]); dv = pder(v); w = zp(F)
    for i in 0:8
        w[i+2] += dv[i+1]; w[i+1] -= lam * dv[i+1]
    end
    for i in 0:6
        w[i+1] += lam * dv[1] * fq(F, KPCO[i+1])
    end
    w
end
function f_from_moments(c, n)
    F = parent(c); f = zp(F)
    for i in 1:6
        f[i+1] = sum(fq(F, MOMINV[i, j]) * c^j * n[j] for j in 1:6)
    end
    f
end

# returns a NamedTuple; fields: Eid (residual vector), rank, detH, memb, tau, L, Sp
function source_and_opposite(c, n, D, T, s, be)
    F = parent(c)
    f = f_from_moments(c, n)
    y = one(F) - c * D; z = one(F) - c * T
    u = padd(Dop(z, f), pscl(s, f))
    Eid = padd(padd(Dop(y, u), u), pscl(-be, f))
    rows = [f, u, pint(f), pint(u)]
    M = matrix(F, 4, 6, [Bmon(r, j) for r in rows, j in 1:6])
    rk = rank(M)
    if rk < 4
        return (Eid = Eid, rank = rk, detH = zero(F), memb = false, tau = zero(F))
    end
    Kb = kernel(M; side = :right)          # 6 x 2
    g = [begin v = zp(F); for i in 1:6; v[i+1] = Kb[i, e]; end; v end for e in 1:2]
    src = [f, u]
    kap = fq(F, QQ(1, 56))
    Hm = matrix(F, 2, 2, [Bp(pder(g[i]), src[j]) - kap * pder(g[i])[1] * pder(src[j])[1] for i in 1:2, j in 1:2])
    T0 = matrix(F, 2, 2, [Bp(ptim(pder(g[i])), src[j]) for i in 1:2, j in 1:2])
    dH = det(Hm)
    if iszero(dH)
        return (Eid = Eid, rank = rk, detH = dH, memb = false, tau = zero(F))
    end
    L = T0 * inv(Hm)
    # coordinates in the basis g: solve on two pivot coordinates of the kernel basis
    Gm = matrix(F, 6, 2, [g[e][i+1] for i in 1:6, e in 1:2])
    piv = nothing
    for a in 1:6, b in a+1:6
        if !iszero(Gm[a, 1] * Gm[b, 2] - Gm[a, 2] * Gm[b, 1])
            piv = (a, b); break
        end
    end
    G2 = matrix(F, 2, 2, [Gm[piv[1], 1] Gm[piv[1], 2]; Gm[piv[2], 1] Gm[piv[2], 2]])
    G2i = inv(G2)
    Sig = zero_matrix(F, 2, 2)
    memb = true
    for i in 1:2
        Lg = padd(pscl(L[i, 1], g[1]), pscl(L[i, 2], g[2]))
        dLg = pder(Lg)
        Sg = padd(ptim(pder(g[i])), pscl(-one(F), dLg))
        for j in 0:6
            Sg[j+1] += dLg[1] * fq(F, KPCO[j+1])
        end
        co = G2i * matrix(F, 2, 1, [Sg[piv[1]+1], Sg[piv[2]+1]])
        res = padd(Sg, pscl(-one(F), padd(pscl(co[1, 1], g[1]), pscl(co[2, 1], g[2]))))
        all(iszero, res) || (memb = false)
        Sig[i, 1] = co[1, 1]; Sig[i, 2] = co[2, 1]
    end
    Sp = Sig + identity_matrix(F, 2)
    a = tr(L * Sp); b = tr(Sp)
    tau = det(a * identity_matrix(F, 2) - b * L)
    return (Eid = Eid, rank = rk, detH = dH, memb = memb, tau = tau, L = L, Sp = Sp)
end
