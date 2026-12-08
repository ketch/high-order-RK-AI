"""Order 14, right end F2: the equations T_i(1') = 0 and D_ij = 0 in double precision (numba).  Unknowns (u,v,x6,x9) and X (mixing of 10', 11')."""
import sys,os
D_=os.path.dirname(os.path.abspath(__file__)); N14=D_+'/n14' if os.path.isdir(D_+'/n14') else D_+'/../order14_nonlinear2'; sys.path.insert(0,N14); sys.path.insert(0,D_)
from rh import *
import linF2_lib as LL
exec(open(D_+'/rhF2_src.py').read())
def lindata(Y):
    """Y = (m,c,w3,w0,wp,w1,w2,d,k) floats"""
    m,c=Y[:2]; b=LL.bofm(m); a=m*b; w=LL.rightnodes(a,b,c); om=[x/c**i for i,x in enumerate(LL.polJ(LL.v0(a,b)))]; nu=np.array([sum(o*math.factorial(i)*math.factorial(j)/math.factorial(i+j+1) for i,o in enumerate(om)) for j in range(8)]); x,t=leftdata(nu,Y[2],Y[3],Y[4],Y[5],Y[6]); cst=constF2(a,b,c,w[0],w[1]); return c,w[0],w[1],x,t,cst
@njit
def allT(h,L):
    c,w,wb,x,t,cst=L; A,cr,R,F,O=rhalfF2(h,c,w,wb,cst); rho,eta,T,f=joindata(cr,R,F,x,t); return A,cr,R,F,rho,eta,T,f
@njit
def b1of(u,v): return 1-(2*v-1)/(12*u*(v-u)*(1-u))-(1-2*u)/(12*v*(v-u)*(1-v))-(6*u*v-4*(u+v)+3)/(12*(1-u)*(1-v))
@njit
def eqs(h,L):
    """T_1, T_2 at stage 1', and n.D^.n, d.D^.n, X (mixing of 10', 11'), scaled"""
    c,w,wb,x,t,cst=L; A,cr,R,F,rho,eta,T,f=allT(h,L); o,d0,d1,fa=quad(1-c,x,t,cr,rho,eta,T,10,True); s=np.sqrt(d0*d0+d1*d1); d0/=s; d1/=s; n0,n1=-d1,d0; q=np.abs(o).max()
    e1=n0*n0*o[0]+2*n0*n1*o[1]+n1*n1*o[2]; e2=d0*n0*o[0]+(d0*n1+d1*n0)*o[1]+d1*n1*o[2]; e3=d0*d0*o[0]+2*d0*d1*o[1]+d1*d1*o[2]; return np.array([T[0,0],T[1,0],e1,e2,-e3/(fa*s*s),q])
