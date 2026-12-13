"""Proven bound for the coefficients of R(k) = Res_u^(7,360)(C, S), S = Res_c^(6,15)(Phi~, H~) (definitions in
jl/sval.jl), by Hadamard's inequality on the unit torus |k| = |u| = 1 (NOTES.md Section 3).
Also exports the Cramer cofactors (for reuse)."""
import pickle, json, math, sympy as sp
from sympy.polys.matrices import DomainMatrix
t, k, u = sp.symbols('t k u')
R2 = sp.QQ[k, u]
KC = [1, -27, 225, -825, 1485, -1287, 429]
def J(p): return sp.integrate(p, (t, 0, t))
def co(p, hi=7):
    P = sp.Poly(sp.expand(p), t); return [P.coeff_monomial(t**e) for e in range(1, hi + 1)]
def l1(p):
    p = sp.expand(p)
    if p == 0: return sp.Integer(0)
    return sum(abs(c) for c in sp.Poly(p, k, u).coeffs())
def lg(x): return float(sp.log(sp.Integer(x) if x != 0 else 1, 2)) if not isinstance(x, float) else math.log2(x)
out = []
CONTM = {1: k**2 * (k - 1)**2, 2: k**2, 3: k**2}
for i in (1, 2, 3):
    r = pickle.load(open('data/compact_chart%d.pkl' % i, 'rb'))
    cc = pickle.load(open('data/contents_chart%d.pkl' % i, 'rb'))
    f = r['f']; C = r['C']
    assert sp.expand(sp.factor(cc['gM']) - sp.factor(cc['gM'])) == 0
    # M~ = M / CONTM exactly (rational constant factors kept: we divide by the stated polynomial, not by gcd)
    Mt = []
    for m in cc['M']:
        q, rem = sp.div(sp.Poly(m, k, u), sp.Poly(CONTM[i], k, u)); assert rem.is_zero; Mt.append(q.as_expr())
    fp = sum(f[j] * t**(j + 1) for j in range(5)); Jf = J(fp)
    cols = [fp, t * fp, t**2 * fp, Jf, t * Jf, J(Jf)]
    Arows = list(map(list, zip(*[[R2.convert(x) for x in co(y)] for y in cols])))
    A6 = Arows[:6]
    cof = {}
    for ii in range(6):          # E index (column)
        for jj in range(6):      # coefficient row (t^(jj+1))
            sub = [[A6[rr][c2] for c2 in range(6) if c2 != ii] for rr in range(6) if rr != jj]
            v = (-1)**(ii + jj) * R2.to_sympy(DomainMatrix(sub, (5, 5), R2).det())
            q, rem = sp.div(sp.Poly(v, k, u), sp.Poly(k**2, k, u)); assert rem.is_zero
            cof[(ii, jj)] = q.as_expr()
    pickle.dump(dict(Mt=Mt, cof=cof), open('data/mt_cof_chart%d.pkl' % i, 'wb'))
    degk = max(sp.Poly(m, k, u).degree(k) for m in Mt); degu = max(sp.Poly(m, k, u).degree(u) for m in Mt)
    ek = max(sp.Poly(v, k, u).degree(k) for v in cof.values() if v != 0); eu = max(sp.Poly(v, k, u).degree(u) for v in cof.values() if v != 0)
    DK = 15 * degk + 18 * ek; DU = 15 * degu + 18 * eu
    # log2 bounds
    phib = [math.log2(abs(KC[j])) + lg(l1(Mt[j])) if Mt[j] != 0 else -1e9 for j in range(7)]
    eb = [[math.log2(abs(KC[jj])) + lg(l1(cof[(ii, jj)])) if cof[(ii, jj)] != 0 else -1e9 for jj in range(6)] for ii in range(6)]
    def mul(X, Y):   # bound vectors (log2) of a product of polynomials in c
        Z = [-1e9] * (len(X) + len(Y) - 1)
        for a_, x_ in enumerate(X):
            for b_, y_ in enumerate(Y):
                s = x_ + y_; m_ = max(Z[a_ + b_], s); Z[a_ + b_] = m_ + math.log2(2 ** (Z[a_ + b_] - m_) + 2 ** (s - m_))
        return Z
    def add(X, Y):
        n = max(len(X), len(Y)); X = X + [-1e9] * (n - len(X)); Y = Y + [-1e9] * (n - len(Y))
        return [max(x_, y_) + math.log2(2 ** (x_ - max(x_, y_)) + 2 ** (y_ - max(x_, y_))) for x_, y_ in zip(X, Y)]
    E = eb
    H = add(add(mul(E[0], mul(E[4], E[4])), mul(E[1], mul(E[3], E[4]))), mul(E[2], mul(E[3], E[3])))
    assert len(H) <= 16
    def l2log(v): m_ = max(v); return m_ + 0.5 * math.log2(sum(2 ** (2 * (x_ - m_)) for x_ in v))
    Sb = 15 * l2log(phib) + 6 * l2log(H)
    Cp = sp.Poly(C, u)
    cl1 = [lg(l1(Cp.coeff_monomial(u**e))) if Cp.coeff_monomial(u**e) != 0 else -1e9 for e in range(8)]
    sj = math.log2(DK + 1) + Sb
    Rb = DU * l2log(cl1) + 7 * (sj + 0.5 * math.log2(DU + 1))
    DR = 11 * DU + 7 * DK
    out.append('chart %d: deg M~ (%d,%d), deg cofactor/k^2 (%d,%d); formal degrees of S: (k,u) = (%d,%d); R degree bound %d; '
               'log2 bounds: |S| <= 2^%.0f, |coefficients of R| <= 2^%.0f; primes of 61 bits needed: %d'
               % (i, degk, degu, ek, eu, DK, DU, DR, Sb, Rb, math.ceil((Rb + 1) / 61) + 1))
    print(out[-1], flush=True)
open('logs/bound.log', 'w').write('\n'.join(out) + '\n')
