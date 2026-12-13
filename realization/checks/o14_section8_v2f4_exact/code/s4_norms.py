"""Step 4: for one cofactor chart R and a pair (p, q) of the polynomials rho1, rho2, rho3, eps in (b, k, c)
(all of which vanish at every solution, s3_rho.py), compute exactly over Z
   r(b,k)  = Res_c(p, q),
   r~(b,k) = 240240^e r - Q P_2   (k-degree <= 4; P_2 has leading k-coefficient 240240),
   N(b)    = Res_k(P_2, r~),
and factor N over Z. Every root b of a solution of the direct system is a root of N:
P_2(b,k) = 0 = r~(b,k) at the solution, and P_2 keeps its k-degree 5 at every b.
Usage: python s4_norms.py R p q      (R as digits, e.g. 1345; p, q in rho1 rho2 rho3 eps)
Writes norms/N_<R>_<p>_<q>.pkl (factor list with multiplicities, as strings) and prints a summary.
"""
import sys, os, pickle, time
import flint
import sympy as S

Rkey = tuple(int(ch) for ch in sys.argv[1])
pn, qn = sys.argv[2], sys.argv[3]
dat = pickle.load(open('rho.pkl', 'rb'))
ctx = flint.fmpz_mpoly_ctx.get(('b', 'k', 'c'), 'lex')
P = ctx.from_dict(dat['charts'][Rkey]['polys'][pn])
Q = ctx.from_dict(dat['charts'][Rkey]['polys'][qn])
b_, k_ = S.symbols('b k')
P2s = S.Poly(S.sympify(dat['P2']), b_, k_)
P2 = ctx.from_dict({(m[0], m[1], 0): int(cf) for m, cf in P2s.terms()})
t0 = time.time()
r = P.resultant(Q, 'c')
print('Res_c done in %.1f s; degrees (b,k,c) =' % (time.time() - t0), r.degrees(), 'terms', len(r), flush=True)
if r == 0:
    print('RESULT: Res_c is identically zero')
    sys.exit(0)

# reduce modulo P2 in k, staying in Z[b,k]
ctx2 = flint.fmpz_mpoly_ctx.get(('b', 'k'), 'lex')
def to2(F):
    return ctx2.from_dict({(m[0], m[1]): int(cf) for m, cf in F.to_dict().items()})
r2 = to2(r)
P22 = to2(P2)
LC = 240240
dP = 5
def kcoeffs(F):
    out = {}
    for (eb, ek), cf in F.to_dict().items():
        out.setdefault(ek, {})[(eb, 0)] = int(cf)
    return {ek: ctx2.from_dict(d) for ek, d in out.items()}
kk = ctx2.gens()[1]
e = 0
t0 = time.time()
while True:
    cs = kcoeffs(r2)
    top = max(cs) if cs else -1
    if top < dP:
        break
    r2 = LC * r2 - cs[top] * kk**(top - dP) * P22
    e += 1
print('reduced mod P2 in %.1f s (multiplier 240240^%d); degrees' % (time.time() - t0, e), r2.degrees(), flush=True)
if r2 == 0:
    print('RESULT: Res_c is divisible by P2')
    sys.exit(0)
t0 = time.time()
N = P22.resultant(r2, 'k')
print('norm done in %.1f s' % (time.time() - t0), flush=True)
Nd = N.to_dict()
Np = flint.fmpz_poly([0])
coeffs = {}
for (eb, ek), cf in Nd.items():
    assert ek == 0
    coeffs[eb] = int(cf)
Np = flint.fmpz_poly([coeffs.get(i, 0) for i in range(max(coeffs) + 1)]) if coeffs else flint.fmpz_poly([0])
if Np == 0:
    print('RESULT: norm identically zero')
    sys.exit(0)
t0 = time.time()
cont, fac = Np.factor()
print('factored in %.1f s; degree %d' % (time.time() - t0, Np.degree()), flush=True)
fl = sorted([(f.degree(), str(f), m) for f, m in fac])
os.makedirs('norms', exist_ok=True)
pickle.dump(dict(R=Rkey, p=pn, q=qn, degree=Np.degree(), content=str(cont), factors=fl),
            open('norms/N_%s_%s_%s.pkl' % (sys.argv[1], pn, qn), 'wb'))
for dgr, f, m in fl:
    print('  factor deg %d mult %d: %s' % (dgr, m, f if dgr <= 4 else f[:80] + '...'))
print('RESULT: degree %d, %d distinct irreducible factors' % (Np.degree(), len(fl)))
