import sys; sys.path.insert(0,'/Users/user/Research/Projects/2026_high_order_exact_RK/lean/scripts')
import sympy as sp
from butcher1985_engine import *
from butcher1985_table import ROWS
c4,c6,c7,be,ga,P,Q,R,S,T=sp.symbols('c4 c6 c7 beta gamma P Q R S T')
z=lambda e: sp.simplify(sp.expand(e))==0
def Y(m,U,sub={}): return sp.expand(ROWS[m][3](U,R,S,None,None).subs(sub,simultaneous=True))
for sb,N in [({Q:0,P:T},n),({P:0,Q:T},n-1)]:
  U=lambda k: u(k,P,Q).subs(sb)
  fN=lambda j: ifac(j+(N-n))
  Ps=be*(c7-c6)-(N+3)*ga; Qs=ga*(1-c7)
  w=lambda j: Ps*fN(j)+Qs*fN(j-1)
  e2=4*w(8)-c4*w(7); e3=3*w(7)-c4*w(6); e4=2*w(6)-c4*w(5)
  I1=be*(c7-c6)*Y(17,U)+ga*Y(11,U,{c6:c7})
  I2=be*(c7-c6)*Y(15,U,{sp.Symbol('c5'):c4})+ga*Y(10,U,{c6:c7})
  I3=be*(c7-c6)*Y(8,U,{sp.Symbol('c5'):c4})+ga*Y(19,U,{c6:c7})
  print(z(I1-T*e2), z(I3-T*(R*e2+S*e3)), z(I2-T*(R*e3+S*e4)))
