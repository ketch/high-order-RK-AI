"""Compare the independently generated forms with the cgpt data file
quartic-tensors.json (data only) and test reflection symmetry."""
import json, sys
import sympy as sp
from forms import *

path = sys.argv[1]
d = json.load(open(path))
t = d['two_quartics']
mons = t['monomial_exponents']
qq, rr, f, g = shapes()
mine = central_forms(f, g) + [B(J(J(qq)), pmul(lin(1 - w), g)), B(pmul(lin(w), f), J(J(rr)))]

def from_json(Fm):
    e = 0
    for a in range(4):          # rows: right shape r_{a+1}
        for b in range(4):      # cols: q_{b+1}
            for k, (ew, eG, eH) in enumerate(mons):
                e += Fm[a][b][k] * r[a] * q[b] * w**ew * G**eG * H**eH
    return sp.expand(e)

js = [from_json(Fm) for Fm in t['integer_bilinear_forms']]
allg = list(q) + list(r) + [w, G, H]
for i, (a, b) in enumerate(zip(mine, js)):
    ratio = sp.cancel(a / b)
    print('form', i + 1, 'ratio mine/json =', ratio, 'constant' if ratio.free_symbols == set() else 'NOT CONSTANT')

# reflection: (q,r,w,G,H) -> (r,q,1-w,H,G); the span of the ten forms over Q(w,G,H) must be preserved
sub = {}
for i in range(4):
    sub[q[i]] = r[i]; sub[r[i]] = q[i]
sub[w] = 1 - w; sub[G] = H; sub[H] = G
refl = [sp.expand(F.subs(sub, simultaneous=True)) for F in mine]
def coeffvec(F):
    P = sp.Poly(F, *allg)
    return P
# compare spans: write each as vector over monomials in q,r,w,G,H with rational coefficients
monos = sorted(set().union(*[set(sp.Poly(F, *allg).monoms()) for F in mine + refl]))
def vec(F):
    P = sp.Poly(F, *allg); dd = dict(zip(P.monoms(), P.coeffs()))
    return [dd.get(m, 0) for m in monos]
for name, idx in [('central 8', range(8)), ('ninth/tenth', range(8, 10))]:
    A = sp.Matrix([vec(mine[i]) for i in idx]); Bm = sp.Matrix([vec(refl[i]) for i in idx])
    print(name, 'rank own', A.rank(), 'rank reflected', Bm.rank(), 'rank joint', A.col_join(Bm).rank())
