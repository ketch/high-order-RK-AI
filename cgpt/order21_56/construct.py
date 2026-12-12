"""Construct a 56-stage explicit method of classical order 21."""
from pathlib import Path
from types import SimpleNamespace
import os
import sys

import mpmath as mp

here = Path(__file__).resolve().parent
src = here.parents[1] / 'realization/moderate/explicit2'
sys.path.insert(0, str(src))
import build20 as m

mp.mp.dps = 260
out = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here/'s56-p21.txt'
os.chdir(src)
numeric = mp
exact_run = bool(os.environ.get('RK21_FIELD'))
if exact_run:
    sys.path.insert(0,str(here.parent/'order21'))
    from exact import configure, Q as q
    mp = configure(m)
else:
    q = mp.mpf
a, d = q(2)/3, q(1)/5
special = [q(1)/6, q(1)/3 + q(1)/70, q(2)/3]

# Use an independent copy of the same dense block for the linear adjoint.
R, _ = m.build_first9(special, list(map(q, (2, 3, 4))))
left_special = [(1-d*R.c[i])/a for i in (1,2,3)]
S, st = m.build_first9(left_special, list(map(q,(2,3,4))))
marks = [q(0)] + [a*x for x, _ in st]
for x in [1-d*R.c[i] for i in range(4, 6)]+[q(2)/13,q(4)/13]:
    S.stage(x/a, 10, m.E_(x/a, 22))
    st.append((x/a, S.n-1))
    marks.append(x)
assert len(marks) == 9
B = m.test_first(S, 9, st)
# In normalized adjoint time u the moment is integral pi(1-t) (t/d)^k dt / d.
poly = [q(1)]
for x in marks:
    poly = m.pmul(poly, [1-x, -q(1)])
mom = [mp.fsum(v/(k+j+1) for j,v in enumerate(poly))/d**(k+1) for k in range(26)]
x1, x2 = q(10), q(11)
psi1 = m.ft(mom,x2)
bottom = m.ft(psi1,x1)
# Retain the 20-stage prefix of the adjoint.
R.n = 20
R.c, R.z = R.c[:20], R.z[:20]
R.A = [row[:20] for row in R.A[:20]]
R.rows = [entry for entry in R.rows if len(entry[2])<=20]
F1,F2 = m.fJ(psi1), m.fJ(mom)
def feasible(node, options):
    restrictions = [p for u in R.U(8) for p in (m.J(u),m.tx(u,node))]
    mat = [[m.app(f,p) for f in options] for p in restrictions]
    basis = m.null(mat,len(options))
    assert basis
    weights = [sum(((i+1)*v[j] for i,v in enumerate(basis)),q(0)) for j in range(len(options))]
    return m.lin(*zip(weights,options)),weights
g, _ = feasible(q(6),[m.E_(q(i),22) for i in range(12,22)])
R.stage(q(6),9,g)
assert len(R.U(8))==1
f, _ = feasible(q(7),[bottom,F1,F2])
R.stage(q(7),9,f)
assert not R.U(8)
R.stage(q(8),9,F1)
R.stage(q(9),9,m.lin((1,bottom),(1,g),(1,F1),(1,F2)))
r = R.row(9,bottom)
for x, functional in ((x1,psi1),(x2,mom)):
    r = R.stage(x,10,functional,mp_row=[-v for v in r])
rho = r
P = SimpleNamespace(I=2, psi=[bottom,psi1,mom], d=d, marks=marks)
D = m.test_second(R, P, rho, 9)
A2 = [list(row) for row in R.A]
z = list(R.z)
# Conjugate by T = I + e_l e_i^T within equal-node blocks.
for i,l in ((6,12), (7,13)):
    assert abs(R.c[i]-R.c[l]) < m.TOL()
    A2[l] = [x+y for x,y in zip(A2[l],A2[i])]
    for row in A2:
        row[i] -= row[l]
    z[l] += z[i]
    for row in [rho, *D]:
        row[i] -= row[l]
assert {i+1 for i,r in enumerate(rho) if abs(r)<m.TOL()} == {2,3,4,5,6}
assert {i+1 for i,c in enumerate(R.c) if any(abs(1-d*c-x)<m.TOL() for x in marks)} == {2,3,4,5,6}
R2 = SimpleNamespace(n=R.n, A=A2, z=z, c=R.c)
# Check the actual transformed adjoint as well as the initial block.
R2.row = lambda j, functional: D[next(i for i, v in enumerate(functional) if v)]
m.test_second(R2, P, rho, 9)
A, b = m.join(S, a, st, B, 9, R2, rho, D, P, 9)
assert len(b)==56 and all(not A[i][j] for i in range(56) for j in range(i,56))
if exact_run:
    # Compare the entire distributed decimal tableau with the exact construction.
    from math import factorial
    import gzip
    import json
    chain = [q(1)]*len(b)
    for k in range(1,23):
        residual = factorial(k)*sum((v*w for v,w in zip(b,chain)),q(0))-1
        assert bool(residual) == (k==22)
        if k < 22:
            chain = [sum((v*w for v,w in zip(row,chain) if v),q(0)) for row in A]
    print('Exact linear chain first fails at order 22.')
    encoded = {}
    alpha_numeric = numeric.sqrt((7+2*numeric.sqrt(7))/21)
    theta_numeric = numeric.sqrt(3)+alpha_numeric
    saved = {}
    for line in (here/'s56-p21.txt').read_text().splitlines():  # s56-p21.txt removed 2026-12-12; see realization/cleanup/METHODS.md
        if line.startswith('#'): continue
        w = line.split()
        saved[tuple(w[:-1])] = numeric.mpf(w[-1])
    worst = numeric.mpf(0)
    for i, row in enumerate(A):
        for key, v in [(('a',str(i+1),str(j+1)),row[j]) for j in range(i)] + [(('b',str(i+1)),b[i])]:
            coeff = v.coefficients()
            if v:
                encoded[' '.join(key)] = [str(t) for t in coeff]
            value = numeric.polyval([numeric.mpf(t.numerator)/t.denominator for t in reversed(coeff)] or [0],theta_numeric)
            worst = max(worst,abs(value-saved.pop(key,0))/max(1,abs(value)))
    assert not saved and worst < numeric.mpf('1e-148'), worst
    payload = json.dumps(encoded,separators=(',',':')).encode()
    (here/'s56-p21-exact.json.gz').write_bytes(gzip.compress(payload,mtime=0))
    print('Exact component identities and join verified. Relative/scaled decimal error:',numeric.nstr(worst,4))
else:
    m.write(str(out), A, b, ['Explicit 56-stage method for classical order 21.','Stepanov-Zhang dense predictor and repeated-node adjoint.'],digits=150)
