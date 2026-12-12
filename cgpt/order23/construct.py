"""Construct a 68-stage explicit method of classical order 23."""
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
out = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here/'s68-p23.txt'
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
S, _ = m.build_first9(special,list(map(q,(2,3,4))))
marks = [q(0)] + [1-d*R.c[i] for i in range(1,6)] + [q(1)/3,q(2)/3]
st = []
targets = [x/a for x in marks[1:4]]
integrals = [m.I_(x,24) for x in targets]
evaluations = [m.E_(x,24) for x in targets]
bad = list(range(1,12))
for k in (2,1,0):
    x = q(8-k)
    fs,rs = zip(*S.avail(9))
    annihilator = [[r[j] if j<len(r) else q(0) for r in rs] for j in bad]
    safe = [m.lin(*zip(v,fs)) for v in m.null(annihilator,len(rs))]
    missing = m.null(safe,10)
    options = integrals[:k+1]+evaluations[:k]
    constraints = [m.tx(u,x) for u in missing]
    weights = m.null([[m.app(f,u) for f in options] for u in constraints],len(options))
    assert weights
    coeff = [sum(((i+1)*v[j] for i,v in enumerate(weights)),q(0)) for j in range(len(options))]
    assert abs(coeff[k])>m.TOL()
    nu = m.lin(*zip(coeff,options))
    mr = S.row(9,[-v for v in m.ft(nu,x)][:10],zero=bad)
    S.stage(x,10,nu,mp_row=mr)
for x in marks[1:]:
    S.stage(x/a,11,m.E_(x/a,24))
    st.append((x/a,S.n-1))
    if len(st)==3:
        assert S.n==32 and not S.U(10)
assert len(marks)==8 and S.n==36
B = m.test_first(S, 10, st)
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
# Compute all coefficient rows with one solve for eleven right-hand sides.
functions, stage_rows = zip(*R.avail(10))
assert len(functions)==11
augmented = [[f[i] for f in functions]+[q(int(i==j)) for j in range(11)] for i in range(11)]
inverse,pivots = m.rref(augmented,11)
assert len(pivots)==11
D = [[sum((inverse[l][11+i]*row[j] for l,row in enumerate(stage_rows) if j<len(row)),q(0))
      for j in range(R.n)] for i in range(11)]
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
    sys.path.insert(0,str(here.parent/"order22_60"))
    from words import verify
    verify(R2,D,rho,mom,10,4,q)
else:
    m.test_second(R2, P, rho, 10)
A, b = m.join(S, a, st, B, 10, R2, rho, D, P, 10)
assert len(b)==68 and all(not A[i][j] for i in range(68) for j in range(i,68))
if exact_run:
    # Compare the entire distributed decimal tableau with the exact construction.
    from math import factorial
    import gzip
    import json
    chain = [q(1)]*len(b)
    for k in range(1,25):
        residual = factorial(k)*sum((v*w for v,w in zip(b,chain)),q(0))-1
        assert bool(residual) == (k==24)
        if k < 24:
            chain = [sum((v*w for v,w in zip(row,chain) if v),q(0)) for row in A]
    print('Exact linear chain first fails at order 24.')
    encoded = {}
    alpha_numeric = numeric.sqrt((7+2*numeric.sqrt(7))/21)
    theta_numeric = numeric.sqrt(3)+alpha_numeric
    saved = {}
    for line in (here/'s68-p23.txt').read_text().splitlines():  # s68-p23.txt removed 2026-12-12; see realization/cleanup/METHODS.md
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
    (here/'s68-p23-exact.json.gz').write_bytes(gzip.compress(payload,mtime=0))
    print('Exact component identities and join verified. Relative/scaled decimal error:',numeric.nstr(worst,4))
else:
    m.write(str(out), A, b, ['Explicit 68-stage method for classical order 23.','Stepanov-Zhang dense predictor and repeated-node adjoint.'],digits=150)
