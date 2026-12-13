"""Check C-b: shared routines (python-flint 0.9). Own implementation from the definitions of README Section 9
and bb/README ("Moments of the scalar identity", "The opposite test").

Source data: P, Q (data/PQ.txt), C (data/C.txt), s, beta, n_2, n_1 (data/params.txt, from code/derive.py).
Residue test at a point (D0, T0, c0) of F_p:
  f in V_6 from m_j(f) = c0^j n_j (j = 1..6); y = 1 - c0 D0, z = 1 - c0 T0; u = D_z f + s f;
  E = (D_y + 1) u - beta f must vanish (consistency of the source equations);
  opposite plane = kernel in V_6 of B(a, .), a in {f, u, Jf, Ju} (rank 4 required at the place);
  H_ij = B(v_i', a_j) - kappa v_i'(0) a_j'(0),  T0_ij = B(t v_i', a_j)  (a = f, u),  L = T0 H^{-1};
  S v = t v' - (L v)' + (L v)'(0) K',  membership S v_i in the plane;  T' = S + I;
  tau = det(tr(L T') I - tr(T') L).
"""
import flint
import sympy as sp

KCO = [0, 1, -27, 225, -825, 1485, -1287, 429]   # K = sum KCO[i] t^i
NMAX = 9


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


class Field:
    """F_p with the pairing B(t^i, t^j) = i! j!/(i+j+1)! and the six-moment inverse."""

    def __init__(self, p):
        self.p = p
        self.Bm = [[fact(i) * fact(j) * pow(fact(i + j + 1), -1, p) % p for j in range(NMAX)] for i in range(NMAX)]
        M = flint.nmod_mat(6, 6, [fact(b + 1) * fact(a + 1) * pow(fact(a + b + 4), -1, p) % p
                                  for a in range(6) for b in range(6)], p)
        self.Minv = M.inv()
        self.kappa = pow(56, -1, p)
        self.K = [v % p for v in KCO]
        self.Kp = self.deriv(self.K)

    # polynomials: lists of residues, index = degree
    def deriv(self, f):
        return [(i * f[i]) % self.p for i in range(1, len(f))] or [0]

    def mul_t(self, f):
        return [0] + list(f)

    def J(self, f):
        p = self.p
        return [0] + [f[i] * pow(i + 1, -1, p) % p for i in range(len(f))]

    def add(self, *fs, coef=None):
        n = max(len(f) for f in fs)
        coef = coef or [1] * len(fs)
        out = [0] * n
        for a, f in zip(coef, fs):
            for i, v in enumerate(f):
                out[i] = (out[i] + a * v) % self.p
        return out

    def B(self, f, g):
        p = self.p
        return sum(f[i] * g[j] % p * self.Bm[i][j] for i in range(len(f)) for j in range(len(g)) if f[i] and g[j]) % p

    def val0(self, f):
        return f[0] if f else 0


def load_source(W):
    """P, Q as dicts {(i,j,k): coeff} (c^i D^j T^k); C as dict {(i,j)}; params as sympy (num, den) pairs."""
    PQ, cur = {}, None
    for line in open(f'{W}/data/PQ.txt'):
        if line.startswith('#'):
            cur = line.split()[1]
            PQ[cur] = {}
            continue
        i, j, k, co = line.split()
        PQ[cur][(int(i), int(j), int(k))] = int(co)
    C = {}
    for line in open(f'{W}/data/C.txt'):
        i, j, co = line.split()
        C[(int(i), int(j))] = int(co)
    D, T = sp.symbols('D T')
    par = {}
    for line in open(f'{W}/data/params.txt'):
        name, expr = line.split('=', 1)
        num, den = sp.fraction(sp.together(sp.sympify(expr)))
        par[name.strip()] = (sp.Poly(sp.expand(num), D, T), sp.Poly(sp.expand(den), D, T))
    return PQ['P'], PQ['Q'], C, par


def ev2(d, D0, T0, p):
    return sum(co * pow(D0, i, p) * pow(T0, j, p) for (i, j), co in d.items()) % p


def evpar(pd, D0, T0, p):
    num, den = pd
    nv = sum(int(co) * pow(D0, i, p) * pow(T0, j, p) for (i, j), co in num.terms()) % p
    dv = sum(int(co) * pow(D0, i, p) * pow(T0, j, p) for (i, j), co in den.terms()) % p
    if dv == 0:
        raise ZeroDivisionError('parameter denominator vanishes at the place')
    return nv * pow(dv, -1, p) % p


def scale_poly(Pd, D0, T0, p):
    """nmod_poly in c of a dict {(i,j,k)} at (D0, T0)."""
    deg = max(i for (i, j, k) in Pd)
    co = [0] * (deg + 1)
    for (i, j, k), v in Pd.items():
        co[i] = (co[i] + v * pow(D0, j, p) * pow(T0, k, p)) % p
    return flint.nmod_poly(co, p)


def poly_in_T(Cd, D0, p):
    deg = max(j for (i, j) in Cd)
    co = [0] * (deg + 1)
    for (i, j), v in Cd.items():
        co[j] = (co[j] + v * pow(D0, i, p)) % p
    return flint.nmod_poly(co, p)


def deriv_dict(Cd, X):
    out = {}
    for (i, j), v in Cd.items():
        if X == 'D' and i > 0:
            out[(i - 1, j)] = out.get((i - 1, j), 0) + i * v
        if X == 'T' and j > 0:
            out[(i, j - 1)] = out.get((i, j - 1), 0) + j * v
    return out


def trace_test(F, par, D0, T0, c0):
    """Residue test at (D0, T0, c0) in F_p. Returns a dict with the residue quantities."""
    p = F.p
    s = evpar(par['s'], D0, T0, p)
    beta = evpar(par['beta'], D0, T0, p)
    n1 = evpar(par['n1'], D0, T0, p)
    n2 = evpar(par['n2'], D0, T0, p)
    n = [n1, n2, 6, 12, 20, 30]
    m = [pow(c0, j + 1, p) * n[j] % p for j in range(6)]
    fco = [sum(int(F.Minv[i, j]) * m[j] for j in range(6)) % p for i in range(6)]
    f = [0] + fco
    y = (1 - c0 * D0) % p
    z = (1 - c0 * T0) % p

    def Dop(lam, v):
        vp = F.deriv(v)
        return F.add(F.mul_t(vp), vp, F.Kp, coef=[1, -lam, lam * F.val0(vp)])

    u = F.add(Dop(z, f), f, coef=[1, s])
    E = F.add(Dop(y, u), u, f, coef=[1, 1, -beta])
    res = {'E_zero': all(v == 0 for v in E)}
    # sanity: the moments of f reproduce c0^j n_j
    res['moments_ok'] = all(F.B(F.J(f), [0] * j + [1]) == m[j - 1] for j in range(1, 7))
    rows_src = [f, u, F.J(f), F.J(u)]
    A = flint.nmod_mat(4, 6, [F.B(a, [0] * k + [1]) for a in rows_src for k in range(1, 7)], p)
    res['rank4'] = A.rank()
    if res['rank4'] != 4:
        return res
    N = A.nullspace()[0]   # columns are a basis of the kernel (first 2 columns)
    basis = []
    for col in range(N.ncols()):
        v = [int(N[r, col]) for r in range(6)]
        if any(v):
            basis.append([0] + v)
    assert len(basis) == 2
    srcs = [f, u]
    H = [[(F.B(F.deriv(vi), a) - F.kappa * F.val0(F.deriv(vi)) * F.val0(F.deriv(a))) % p for a in srcs] for vi in basis]
    T0m = [[F.B(F.mul_t(F.deriv(vi)), a) for a in srcs] for vi in basis]
    detH = (H[0][0] * H[1][1] - H[0][1] * H[1][0]) % p
    res['detH'] = detH
    if detH == 0:
        return res
    Hinv = flint.nmod_mat(2, 2, [H[0][0], H[0][1], H[1][0], H[1][1]], p).inv()
    Lm = flint.nmod_mat(2, 2, [T0m[0][0], T0m[0][1], T0m[1][0], T0m[1][1]], p) * Hinv
    L = [[int(Lm[i, j]) for j in range(2)] for i in range(2)]
    Sv = []
    for i in range(2):
        Lv = F.add(basis[0], basis[1], coef=[L[i][0], L[i][1]])
        Lvp = F.deriv(Lv)
        Sv.append(F.add(F.mul_t(F.deriv(basis[i])), Lvp, F.Kp, coef=[1, -1, F.val0(Lvp)]))
    mem = [F.B(a, sv) for sv in Sv for a in rows_src]
    res['membership_residue_zero'] = all(v == 0 for v in mem)
    if not res['membership_residue_zero']:
        res['excluded'] = True
        res['reason'] = 'membership fails'
        return res
    # coordinates of S v_i in the basis: solve with a unit 2x2 minor of the basis matrix
    piv = None
    for a in range(1, 7):
        for b in range(a + 1, 7):
            if (basis[0][a] * basis[1][b] - basis[0][b] * basis[1][a]) % p:
                piv = (a, b)
                break
        if piv:
            break
    a, b = piv
    Bm = flint.nmod_mat(2, 2, [basis[0][a], basis[1][a], basis[0][b], basis[1][b]], p)
    Smat = []
    for i in range(2):
        sv = Sv[i] + [0] * (7 - len(Sv[i]))
        x = Bm.solve(flint.nmod_mat(2, 1, [sv[a], sv[b]], p))
        coords = [int(x[0, 0]), int(x[1, 0])]
        recon = F.add(basis[0], basis[1], coef=coords)
        recon = recon + [0] * (7 - len(recon))
        assert all((recon[k] - sv[k]) % p == 0 for k in range(7))
        Smat.append(coords)
    Tp = [[(Smat[i][j] + (1 if i == j else 0)) % p for j in range(2)] for i in range(2)]
    trT = (Tp[0][0] + Tp[1][1]) % p
    # row convention: L o T' has matrix T' L; its trace equals tr(L T')
    trLT = sum(L[i][k] * Tp[k][i] for i in range(2) for k in range(2)) % p
    trL = (L[0][0] + L[1][1]) % p
    detL = (L[0][0] * L[1][1] - L[0][1] * L[1][0]) % p
    tau = (trLT * trLT - trLT * trT * trL + trT * trT * detL) % p
    res.update({'trT': trT, 'trLT': trLT, 'tau': tau, 'eigs_L_disc': (trL * trL - 4 * detL) % p})
    res['excluded'] = tau != 0
    res['reason'] = 'tau nonzero' if tau else 'tau zero'
    return res
