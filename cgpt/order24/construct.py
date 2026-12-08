"""Construct a 74-stage explicit method of classical order 24."""
from pathlib import Path
from types import SimpleNamespace
import os
import sys

import mpmath as mp

here = Path(__file__).resolve().parent
src = here.parents[1] / 'realization/moderate/explicit2'
sys.path.insert(0, str(src))
import build20 as m

# The two dense blocks and all polynomial functionals are computed in K.
sys.path.insert(0,str(here.parent/'order21'))
from exact import configure, Q as q
from circuit import Circuit
from adjoint import make
from math import factorial, prod
from fractions import Fraction
from contextlib import redirect_stdout
from io import StringIO
os.chdir(src)
mp = configure(m)
a, d = q(2)/3, q(1)/5
special = [q(1)/6, q(1)/3 + q(1)/70, q(2)/3]

# Use an independent copy of the same dense block for the linear adjoint.
R, _ = m.build_first9(special, list(map(q, (2, 3, 4))))
S, _ = m.build_first9(special,list(map(q,(2,3,4))))
marks = [q(0)] + [1-d*R.c[i] for i in range(1,6)] + [q(2)/3]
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
assert len(marks)==7 and S.n==35
B = m.test_first(S, 10, st)
# In normalized adjoint time u the moment is integral pi(1-t) (t/d)^k dt / d.
poly = [q(1)]
for x in marks:
    poly = m.pmul(poly, [1-x, -q(1)])
mom = [mp.fsum(v/(k+j+1) for j,v in enumerate(poly))/d**(k+1) for k in range(26)]
# Certify the adjoint seed rows used in all subsequent adding-a-stage steps.
# The first coordinate is the exact evaluation at zero in every degree.
assert not R.c[0] and not any(R.A[0]) and not(R.z[0]-1)
retained=[(min(j,10),f,r) for j,f,r in R.rows if j>=9]
words=[(R.z,q(1))]
for k in range(11):
    for v,g in words:
        for grade,f,r in retained:
            if k<=grade: assert not (sum((x*y for x,y in zip(r,v) if x),q(0))-g*f[k])
    if k<10:
        words=[entry for v,g in words for entry in
               (([sum((a*w for a,w in zip(row,v) if a),q(0)) for row in R.A],g/(k+1)),
                ([a*w for a,w in zip(R.c,v)],g))]
print('Certified seed adjoint through degree ten; evaluation at zero holds in all degrees.',flush=True)
circuit=Circuit()
K=circuit.constant
right,rho,D=make(m,q,circuit,R,mom)
for i,x in enumerate(right.c):
    marked=any(not(1-d*x-v) for v in marks)
    if marked: assert not rho[i]
    else: assert abs(rho[i])
print('Exact functional decompositions, chain, coefficient basis and support verified.',flush=True)

# Apply Theorem E to circuit-valued rows. Distinctness and the zero branch
# for the joining scales are already certified in K above.
for i,x in enumerate(marks):
    for y in marks[:i]: assert abs(K(x)-K(y))
right.c=list(map(K,right.c))
left=SimpleNamespace(n=S.n,A=[list(map(K,row)) for row in S.A])
parameters=SimpleNamespace(d=K(d),marks=list(map(K,marks)))
ops=SimpleNamespace(fsum=lambda values:sum(values,circuit.zero),fprod=prod,
                    beta=lambda i,j:K(Fraction(factorial(i-1)*factorial(j-1),factorial(i+j-1))),
                    nstr=lambda v,k:str(abs(v)))
for name in ('parts','second'):
    module=sys.modules[name]
    module.mp,module.mpf,module.TOL=ops,K,lambda:1e-12
# The shared printer reports magnitudes, which have no meaning for circuit node IDs.
with redirect_stdout(StringIO()):
    A,b=m.join(left,K(a),[(K(x),j) for x,j in st],[list(map(K,r)) for r in B],10,
               right,rho,D,parameters,11)
assert len(b)==74 and all(not A[i][j] for i in range(74) for j in range(i,74))
circuit.dump(here/'s74-p24-exact.json.gz',A,b)
print('Exact tableau saved with',len(circuit.nodes),'arithmetic nodes.',flush=True)
