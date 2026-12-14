"""Support and first derivative of the inverse-trace numerator on small exact fibres."""
import sys
from fractions import Fraction
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ia_curve import a,b,pol,curves
from algebraic import Fibre
from round3_singular_ia import det


cert=[list(map(int,r.split())) for r in open(sys.argv[1])]
factor_rows=[list(map(int,r.split())) for r in open(sys.argv[2])]
assert sorted((row[1]-1,row[0]) for row in factor_rows)==[(1,3),(2,1),(6,2),(422,1)]
assert [row[2:] for row in factor_rows if row[1]==2]==[[-1,1]]
P,Q,(C,)=curves()
rows=[[pol(0)]*i+r+[pol(0)]*(n-1-i) for r,n in [(P,6),(Q,5)] for i in range(n)]
V,U=[(-1)**j*det([r[:j]+r[j+1:] for r in rows]) for j in (0,1)]
common=V.gcd(U);V,U=V/common,U/common
import sympy as sp
x,y=sp.symbols('a b')
def derivative(v,var):return pol(str(sp.sympify(str(v).replace('^','**')).diff(var)).replace('**','^'))
ct,cd=derivative(C,y),derivative(C,x)
for mu,n,*h in factor_rows:
    if n>8 or n==2:continue
    H=sum((v*a**j for j,v in enumerate(h)),pol(0))
    F=Fibre(H);g=F.get(C).monic()
    guard=F.get(b*(b-1)*(b-a)*U).rem(g)*F.get(ct).rem(g)**2
    guard=guard.rem(g)
    print('[X] base degree',n-1,'full T degree',g.degree(),flush=True)
    # Powers of a modulo H; simultaneous accumulation avoids high-degree algebraic extensions.
    dim=n-1; powers=[[Fraction(1)]+[Fraction(0)]*(dim-1)]
    for j in range(478):
        v=powers[-1]; powers.append([l-v[-1]*Fraction(r,h[-1]) for l,r in zip([0]+v[:-1],h)])
    def evaluate(deriv):
        out={}
        for k,row in enumerate(cert[1:]):
            coefficients=[j*row[j] for j in range(1,len(row))] if deriv else row
            vals=[sum(z*q[i] for z,q in zip(coefficients,powers)) for i in range(dim)]
            out[(k,)]=F.field.new([sp.QQ(v.numerator,v.denominator) for v in vals[::-1]])
        return F.ring.from_dict(out)
    W=evaluate(False)
    tests=[W]
    if mu==2:tests.append(F.get(ct)*evaluate(True)-F.get(cd)*W.diff(F.b))
    for order,test in enumerate(tests):
        remainder=(test.rem(g)*guard).rem(g)
        print('[X] guard-saturated fibre',n-1,'jet order',order,'remainder zero',not remainder,flush=True)
        assert not remainder
