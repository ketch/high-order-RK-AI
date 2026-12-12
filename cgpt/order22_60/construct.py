"""Construct a 60-stage explicit method of classical order 22."""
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
out = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here/'s60-p22.txt'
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
for x in [1-d*R.c[i] for i in range(4, 6)]:
    S.stage(x/a, 10, m.E_(x/a, 22))
    st.append((x/a, S.n-1))
    marks.append(x)
assert len(marks)==7
B = m.test_first(S, 9, st)
# In normalized adjoint time u the moment is integral pi(1-t) (t/d)^k dt / d.
poly = [q(1)]
for x in marks:
    poly = m.pmul(poly, [1-x, -q(1)])
mom = [mp.fsum(v/(k+j+1) for j,v in enumerate(poly))/d**(k+1) for k in range(26)]
# Replace all three evaluation stages at the end of the adjoint seed.
R.nl = False
R.n = 23
R.c, R.z = R.c[:23], R.z[:23]
R.A = [row[:23] for row in R.A[:23]]
R.rows = [entry for entry in R.rows if len(entry[2]) <= 23]
nodes = list(map(q,(11,12,13,14)))
psi = [mom]
for x in reversed(nodes):
    psi.insert(0,m.ft(psi[0],x))
F = [psi[0]] + [m.fJ(f) for f in psi[1:]]
prepared = []
for i,k in enumerate((4,3,2)):
    x = q(6+i)
    options = F[:k+1] + psi[1:k]
    restrictions = [p for u in R.U(9) for p in (m.J(u),m.tx(u,x))]
    assert len(restrictions)==2*(3-i)
    basis = m.null([[m.app(f,u) for f in options] for u in restrictions],len(options))
    assert basis
    weights = [sum(((j+1)*v[l] for j,v in enumerate(basis)),q(0)) for l in range(len(options))]
    assert abs(weights[k])>m.TOL()
    g = m.lin(*zip(weights,options))
    prepared.append(g)
    R.stage(x,10,g)
assert not R.U(9)
R.stage(q(9),10,F[1])
R.stage(q(10),10,m.lin(*[(1,f) for f in [F[0],F[1],*prepared]]))
r = R.row(10,psi[0])
for x,f in zip(nodes,psi[1:]):
    r = R.stage(x,11,f,mp_row=[-v for v in r])
rho = r
P = SimpleNamespace(I=4, psi=psi, d=d, marks=marks)
D = [R.row(10,[q(int(i==j)) for i in range(11)]) for j in range(11)]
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
if exact_run:
    from words import verify
    verify(R2,D,rho,mom,10,4,q)
else:
    m.test_second(R2, P, rho, 10)
A, b = m.join(S, a, st, B, 9, R2, rho, D, P, 10)
assert len(b)==60 and all(not A[i][j] for i in range(60) for j in range(i,60))
if exact_run:
    # Compare the entire distributed decimal tableau with the exact construction.
    from math import factorial
    import gzip
    import json
    chain = [q(1)]*len(b)
    for k in range(1,24):
        residual = factorial(k)*sum((v*w for v,w in zip(b,chain)),q(0))-1
        assert bool(residual) == (k==23)
        if k < 23:
            chain = [sum((v*w for v,w in zip(row,chain) if v),q(0)) for row in A]
    print('Exact linear chain first fails at order 23.')
    encoded = {}
    alpha_numeric = numeric.sqrt((7+2*numeric.sqrt(7))/21)
    theta_numeric = numeric.sqrt(3)+alpha_numeric
    saved = {}
    for line in (here/'s60-p22.txt').read_text().splitlines():  # s60-p22.txt removed 2026-12-12; see realization/cleanup/METHODS.md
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
    (here/'s60-p22-exact.json.gz').write_bytes(gzip.compress(payload,mtime=0))
    print('Exact component identities and join verified. Relative/scaled decimal error:',numeric.nstr(worst,4))
else:
    m.write(str(out), A, b, ['Explicit 60-stage method for classical order 22.','Stepanov-Zhang dense predictor and repeated-node adjoint.'],digits=150)
