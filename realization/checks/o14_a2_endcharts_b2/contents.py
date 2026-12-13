"""Exact polynomial contents (in k,u) of the seven signed normal minors M_j(f(k,u)) and of the 36 Cramer cofactors
(pivot: coefficient row 7 deleted) for the compact shapes; and the base-point eliminants Res_u(C, f_j)."""
import pickle, sympy as sp, time
from sympy.polys.matrices import DomainMatrix
t, k, u = sp.symbols('t k u')
R2 = sp.QQ[k, u]
def J(p): return sp.integrate(p, (t, 0, t))
def co(p, hi=7):
    P = sp.Poly(sp.expand(p), t); return [P.coeff_monomial(t**e) for e in range(1, hi + 1)]
log = []
for i in (1, 2, 3):
    r = pickle.load(open('data/compact_chart%d.pkl' % i, 'rb'))
    f = r['f']; C = r['C']
    fp = sum(f[j] * t**(j + 1) for j in range(5)); Jf = J(fp)
    cols = [fp, t * fp, t**2 * fp, Jf, t * Jf, J(Jf)]
    Arows = list(map(list, zip(*[[R2.convert(c) for c in co(y)] for y in cols])))   # 7 x 6
    M = []
    for j in range(7):
        sub = [Arows[rr] for rr in range(7) if rr != j]
        M.append((-1)**j * R2.to_sympy(DomainMatrix(sub, (6, 6), R2).det()))
    gM = 0
    for m in M: gM = sp.gcd(gM, m)
    A6 = Arows[:6]
    gE = 0
    for ii in range(6):
        for jj in range(6):
            sub = [[A6[rr][cc] for cc in range(6) if cc != ii] for rr in range(6) if rr != jj]
            gE = sp.gcd(gE, R2.to_sympy(DomainMatrix(sub, (5, 5), R2).det()))
    Mt = [sp.cancel(m / gM) for m in M]
    log.append('chart %d: content of M_j: %s; M~ bidegree %s; common content of the Cramer cofactors: %s'
               % (i, sp.factor(gM), sp.Poly(Mt[0], k, u).degree_list(), sp.factor(gE)))
    # base points of f on the closure of C (formal u-degree 2 for every f_j)
    Ps = [sp.Poly(C, u), ]
    res = []
    for j in range(5):
        fj = sp.Poly(f[j], u)
        # formal-degree resultant: pad with the formal degree 2
        res.append(sp.resultant(C, f[j], u) if fj.degree() == 2 else None)
    log.append('chart %d: u-degrees of f_j: %s' % (i, [sp.Poly(y, u).degree() for y in f]))
    g = 0
    for rr in res: g = sp.gcd(g, rr)
    log.append('chart %d: gcd_j Res_u(C, f_j) = %s' % (i, sp.factor(g)))
    pickle.dump(dict(M=M, gM=gM, Mt=Mt, gE=gE, base=g), open('data/contents_chart%d.pkl' % i, 'wb'))
    print('\n'.join(log[-3:]), flush=True)
open('logs/contents.log', 'w').write('\n'.join(log) + '\n')
