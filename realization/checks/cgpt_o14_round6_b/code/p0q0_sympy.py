"""Checker B round 6: P(0), Q(0) symbolically (own code, sympy), their resultant in D and its factors.
Cross-check for task1_header.jl (Nemo). The rows and P(0), Q(0) follow our round-5 derivation (core.jl)."""
import sys, time
import sympy as sp
a, D = sp.symbols('a D')
st = sys.argv[1]
t0 = time.time()
if st == 'IIa':
    A = a**3*(6*a**2-15*a+10); hi = [j*(a**(j-1)-A) for j in range(2, 7)]
else:
    P = [sp.Integer(1)]; W = [sp.Integer(0)]
    for j in range(2, 6): P.append(a*P[-1]); W.append(a*W[-1]+j)
    op = lambda v: 2*v[4]-6*v[3]+5*v[2]
    hi = [sp.expand(p*op(W)-w*op(P)) for p, w in zip(P, W)]
g = sp.gcd_list(hi); hi = [sp.cancel(h/g) for h in hi]
n = {j: hi[j-2] for j in range(2, 7)}
Tt, s, be = sp.symbols('T s beta')
eqs = [j*(j-1)*D*Tt*n[j-2] + j*(D*s-(j+1)*(D+Tt))*n[j-1] + ((j+1)*(j+2-s)-be)*n[j] for j in (4, 5, 6)]
sol = sp.solve(eqs, [Tt, s, be], dict=True)[0]
T_, s_, b_ = [sp.cancel(sol[v]) for v in (Tt, s, be)]
for j in (3, 2):
    rest = j*(D*s_-(j+1)*(D+T_))*n[j-1] + ((j+1)*(j+2-s_)-b_)*n[j]
    n[j-2] = sp.cancel(-rest/(j*(j-1)*D*T_))
P0 = -n[0]
Q0 = sp.cancel(D*(s_-2)*n[0] - 2*T_*n[0] - (2*(s_-3)+b_)*n[1])
P0n = sp.numer(sp.together(P0)); Q0n = sp.numer(sp.together(Q0))
print('solved', round(time.time()-t0, 1), 's; deg_D P0 num', sp.degree(P0n, D), 'deg_D Q0 num', sp.degree(Q0n, D), flush=True)
R = sp.resultant(sp.Poly(P0n, D), sp.Poly(Q0n, D))
print('resultant degree in a', sp.degree(R, a), round(time.time()-t0, 1), 's', flush=True)
fl = sp.factor_list(sp.Poly(R, a))
print('factor degrees and multiplicities', sorted([(f.degree(), e) for f, e in fl[1]]), round(time.time()-t0, 1), 's')
for f, e in fl[1]:
    if f.degree() >= 9:
        c = [int(x) for x in reversed(f.all_coeffs())]
        if c[-1] < 0: c = [-x for x in c]
        print('factor degree', f.degree(), 'mult', e, 'ascending', ' '.join(map(str, c)))
# candidate small factors for hfactor.c: (a-1), and for IIa 6a^2-15a+10, then the R_d (d >= 9), ascending
out = ['-1 1'] + (['10 -15 6'] if st == 'IIa' else [])
for f, e in sorted(fl[1], key=lambda fe: fe[0].degree()):
    if f.degree() >= 9:
        c = [int(x) for x in reversed(f.all_coeffs())]
        if c[-1] < 0: c = [-x for x in c]
        out.append(' '.join(map(str, c)))
open(f'data/candidates_{st}.txt', 'w').write('\n'.join(out) + '\n')
# export the numerators of P(0) and Q(0) (lines "i j coefficient" for a^i D^j), for task2_fibre.jl
with open(f'data/P0Q0_{st}.txt', 'w') as fo:
    for name, poly in (('P0', P0n), ('Q0', Q0n)):
        pp = sp.Poly(poly, a, D)
        terms = pp.terms()
        fo.write(f'{name} {len(terms)}\n')
        for (i, j), cf in terms:
            assert cf.is_integer, cf
            fo.write(f'{i} {j} {int(cf)}\n')
