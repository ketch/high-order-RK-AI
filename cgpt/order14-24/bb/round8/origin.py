"""Exact initial system for the 32 branches with X/k of degree 16."""
import sympy as S
Y,d,t,H=S.symbols("Y d t H")
a=[H,1+Y-Y**2,Y*(1-Y),-Y**2,(18-10*Y)*Y**2,(20-10*Y)*Y**2,(20-10*Y)*Y**2]
E=[(6*d-2*t)*H+20*a[1]]
for j in range(2,5):
    E.append(j*(j-1)*d*t*a[j-2]+j*((13-j)*d-(j+1)*t)*a[j-1]+(j-5)*(j-6)*a[j])
T=S.solve(E[2],t)[0]
H0=S.solve(E[0],H)[0].subs(t,T)
P,Q=[S.cancel(e.subs(H,H0).subs(t,T)).as_numer_denom()[0] for e in (E[1],E[3])]
U=S.resultant(P,Q,d)


# It suffices to check the initial system at one prime. Each factor lifts
# by the four by four Jacobian, with a further two choices of r.
p=1000003
phi,=[v for v,m in S.factor_list(U)[1] if S.degree(v,Y)==16]
f=S.Poly(phi,Y,modulus=p).monic()
assert f.degree()==16 and S.gcd(f,f.diff()).degree()==0
R=[v for v in S.subresultants(P,Q,d) if S.degree(v,d)==1][0]
class V:
    def __init__(self,u):
        self.x=u%f if isinstance(u,S.Poly) else S.Poly(u,Y,modulus=p)%f
    def __add__(self,b):return V(self.x+asv(b).x)
    def __neg__(self):return V(-self.x)
    def __sub__(self,b):return self+-b
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):return V(self.x*asv(b).x)
    __radd__=__add__
    __rmul__=__mul__
    def inv(self):return V(S.invert(self.x,f))
    def zero(self):return self.x.is_zero
def asv(x):return x if isinstance(x,V) else V(x)
def det(M):
    if not M:return V(1)
    return sum((-1)**j*asv(v)*det([r[:j]+r[j+1:] for r in M[1:]]) for j,v in enumerate(M[0]))
def solve(M,b):
    c=det(M).inv()
    return [det([r[:j]+[u]+r[j+1:] for r,u in zip(M,b)])*c for j in range(len(b))]
def transpose(m):return list(map(list,zip(*m)))
def mm(a,b):return [[sum(asv(x)*y for x,y in zip(row,col)) for col in transpose(b)] for row in a]
dv=-V(R.subs(d,0))*V(R.diff(d)).inv()
y=V(Y)
a=[V(0)]+[V(u) for u in a[1:]]
tv=-(30*dv*a[2]+6*a[3])*(6*dv*a[1]-12*a[2]).inv()
a[0]=-20*a[1]*(6*dv-2*tv).inv()
def evaluate(eq):
    res=V(0)
    for (i,j,l),b in S.Poly(eq,d,t,H).terms():
        w=V(b)
        for z in [dv]*i+[tv]*j+[a[0]]*l:w=w*z
        res=res+w
    return res
assert all(evaluate(row).zero() for row in E)
assert not evaluate(E[0]+1).zero()
det([[evaluate(row.diff(x)) for x in (Y,d,t,H)] for row in E]).inv()
for v in a+[dv,tv,dv-tv,dv-y,tv-y,y,2-y,y-1,15*y*y-46*y+27,12*dv*a[2]-20*a[3]]:v.inv()
b=[6*a[0]]+[(12-j)*a[j]+j*tv*a[j-1] for j in range(1,5)]
J=range(1,5)
F=[[j*v[j-1] for j in J] for v in (a,b)]
G=[[0]+[j*(j-1)*v[j-2] for j in range(2,5)] for v in (a,b)]
T=[[j*r[j-1] for j in J] for r in F]
Z=[solve([r[:2] for r in F],[-r[j] for r in F])+[V(int(i==j)) for i in (2,3)] for j in (2,3)]
HH=mm(Z,transpose(G))
L=[solve(transpose(HH),row) for row in mm(Z,transpose(T))]
W=mm(L,Z)
S0=[[(j+1)*(u[j-1]-(v[j] if j<4 else 0)) for j in J] for u,v in zip(Z,W)]
S1=[r[2:] for r in S0]
assert all((x-y).zero() for r,s in zip(mm(S1,Z),S0) for x,y in zip(r,s))
tr=lambda m:m[0][0]+m[1][1]
w=tr(mm(L,S1))
det([[(w if i==j else 0)-tr(S1)*L[i][j] for j in (0,1)] for i in (0,1)]).inv()
print("p",p,"16 simple initial points x 2 signs, order 2, count 64, perturbed row rejected")

# Old boundary groups. The first two use k itself as separating variable.
import json
from pathlib import Path
old=json.loads((Path(__file__).resolve().parents[1]/'round7'/'boundary.json').read_text())
def basepoly(x):
    return S.Poly.from_list(list(reversed(x)),Y,modulus=p)
G=Y*(Y-1)*(Y-2)*(6*Y**2-15*Y+10)
for x in [old['zero'][i]['h'] for i in range(2)]+[
        [1,-6,-9,66,585,-918,360],[-1,7,-7,10],[1,-3,-9,6],
        [1,1,-9,6],[-6,-7,6],[-13,-11,-23,22],[-17,-17,18],[-5,3],[-3,2]]:
    assert S.gcd(S.Poly(G,Y,modulus=p),basepoly(x)).degree()==0
print("round-seven finite boundary supports disjoint")

