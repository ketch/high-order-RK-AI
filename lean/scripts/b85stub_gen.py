import sys; sys.path.insert(0,'/Users/user/Research/Projects/2026_high_order_exact_RK/lean/scripts')
import sympy as sp
from butcher1985_engine import *
c4,c5,c6,c8,c9,c10,R,S=sp.symbols('c4 c5 c6 c8 c9 c10 R S')
D=R*A+S*I
def val(op): return sp.expand(evaluate(op)[0]/F)
H=[val(h*shift(c4)*D) for h in [A*A*A*A,A*A*A,A*A,A]]
Fo=[(c10*I-C)*A*A*A*shift(c4)*D,(c10*I-C)*(c9*I-C)*A*(c6*I-C)*shift(c4)*D,(c10*I-C)*(c9*I-C)*A*A*shift(c4)*D,(c10*I-C)*A*A*(c6*I-C)*shift(c4)*D]
Fv=[val(o) for o in Fo]
for f in Fv+H: print('den', sp.Poly(f, n,R,S,c4,c6,c9,c10).coeffs() and max(sp.denom(c) for c in sp.Poly(f,n,R,S,c4,c6,c9,c10).coeffs()))
e6,e9,e10=1-c6,1-c9,1-c10
target=sp.expand(Fv[0]*Fv[1]-Fv[2]*Fv[3]+(n+1)*e6*e9*e10*H[0]*H[3])
mons=[R*c4**k for k in range(4)]+[S*c4**k for k in range(4)]
X=sp.symbols('x0:16')
l1=sum(X[i]*mons[i] for i in range(8)); l2=sum(X[8+i]*mons[i] for i in range(8))
sol=sp.solve(sp.Poly(sp.expand(target-l1*H[1]-l2*H[2]),R,S,c4).coeffs(),X,dict=True)[0]
fr={x:0 for x in X if x not in sol}
L1=sp.expand(sp.together(l1.subs(sol).subs(fr)*(n+6))); L2=sp.expand(sp.together(l2.subs(sol).subs(fr)*(n+6)))
L1=sp.expand(sp.cancel(L1)); L2=sp.expand(sp.cancel(L2))
print('poly?', sp.Poly(L1,n,R,S,c4,c6,c9,c10).is_polynomial if hasattr(sp.Poly,'x') else '', sp.denom(sp.together(L1)), sp.denom(sp.together(L2)))
print('check', sp.expand((n+6)*target-L1*H[1]-L2*H[2])==0)
# case 16 G
G=[val(o*D) for o in [shift(c8)*A*shift(c5)*A, A*A*A*A, shift(c8)*A*A*A, A*A*shift(c5)*A]]
for f in G: print('Gden', max(sp.denom(c) for c in sp.Poly(f,n,R,S,c5,c8).coeffs()))
# product for S=0 and R=0
prod=sp.expand(G[0]*G[1]-G[2]*G[3])
print('S=0', sp.factor(prod.subs(S,0)), ' R=0', sp.factor(prod.subs(R,0)))
print('general', sp.factor(prod))
import pickle; pickle.dump(dict(H=H,Fv=Fv,L1=L1,L2=L2,G=G),open('polys.pkl','wb'))
