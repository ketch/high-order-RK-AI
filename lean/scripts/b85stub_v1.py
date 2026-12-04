import sys; sys.path.insert(0,'/Users/user/Research/Projects/2026_high_order_exact_RK/lean/scripts')
import sympy as sp
from butcher1985_engine import *
from butcher1985_table import ROWS
c4,c5,c6,c7,c8,c9,c10=sp.symbols('c4 c5 c6 c7 c8 c9 c10')
be,ga,de,g=sp.symbols('beta gamma delta g')
z=lambda e: sp.simplify(sp.expand(e))==0
def Y(m,U,R=None,S=None,Rb=None,Sb=None,sub={}):
    return sp.expand(ROWS[m][3](U,R,S,Rb,Sb).subs(sub,simultaneous=True))
ok=True
for bn,bd in BCASES.items():
  U=lambda k,bd=bd:u(k,bd['P'],bd['Q'])
  Bs=be*(c7-c6)*(bd['op']*A)-ga*(bd['op']*(c7*I-C))
  ok&=z(evaluate(Bs*shift(c4)*A*A)[0]-(be*(c7-c6)*Y(17,U)+ga*Y(11,U,sub={c6:c7})))
  for dn,dd in DCASES.items():
    R,S=dd['R'],dd['S']
    ok&=z(evaluate(Bs*shift(c4)*dd['op'])[0]-(be*(c7-c6)*Y(15,U,R,S,sub={c5:c4})+ga*Y(10,U,R,S,sub={c6:c7})))
    ok&=z(evaluate(Bs*shift(c4)*A*dd['op'])[0]-(be*(c7-c6)*Y(8,U,R,S,sub={c5:c4})+ga*Y(19,U,R,S,sub={c6:c7})))
    Ds=de*(A*dd['op'])-g*(shift(c4)*dd['op'])
    ok&=z(evaluate(A*A*A*(c7*I-C)*Ds)[0]-(-de*Y(13,None,R,S,sub={c6:c7})+g*Y(9,None,R,S,sub={c6:c7})))
    ok&=z(evaluate(bd['op']*(c7*I-C)*Ds)[0]-(-de*Y(16,U,R,S,sub={c5:c7})+g*Y(10,U,R,S,sub={c6:c7})))
    ok&=z(evaluate(bd['op']*A*(c7*I-C)*Ds)[0]-(-de*Y(8,U,R,S,sub={c5:c7})+g*Y(2,U,R,S,sub={c6:c7})))
print('Bstar/Dstar decompositions',ok)
# M bilinear generic
us=sp.symbols('u0:5'); R,S=sp.symbols('R S'); U=lambda k:us[k]
u0,u1,u2,u3=us[:4]
M=sp.Matrix([[u0*u1*R*S,(u0*u2-u1**2)*R*S],[u0*u1*R**2+2*u0*u2*R*S+u1*u2*S**2,(u0*u2-u1**2)*R**2+(u0*u3-u1*u2)*R*S+(u1*u3-u2**2)*S**2]])
bil=lambda a,b:(sp.Matrix([[1,a]])*M*sp.Matrix([1,b]))[0]
print('bil1',z(Y(1,U,R,S)*Y(2,U,R,S)-Y(3,U,R,S)*Y(4,U,R,S)-bil(c4,c6)))
print('bil2',z(Y(1,U,R,S)*Y(5,U,R,S)-Y(3,U,R,S)*Y(6,U,R,S)-bil(c4,c7)))
print('bil3',z(Y(1,U,R,S)*Y(7,U,R,S)-Y(6,U,R,S)*Y(8,U,R,S)-bil(c5,c7)))
print('det',z(M.det()-R*S**2*(u0*R+u1*S)*(u0*u1*u3-2*u0*u2**2+u1**2*u2)))
