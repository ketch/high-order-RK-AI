"""Lemma V: interval verification of the inequalities (0)-(iii) of NOTES.md, Section 3. Parameters w = 1/x3 and eta = eps/x1."""
import numpy as np
from fractions import Fraction as Fr
from interval import I, dn, up
q=I.q
def sqrt(a): assert (a.l>=0).all(); return I(np.maximum(dn(np.sqrt(a.l)),0),up(np.sqrt(a.h)))
def setup(w):
    Q={k:w*q(Fr(1,k+2))-q(Fr(1,k+1)) for k in (1,2,3,4)}
    # S=x1+x2, P=x1 x2 as rational functions of w: expanded numerators and denominator (exact coefficients)
    def poly(f,g,s,f2,g2):   # Q_f Q_g + s Q_f2 Q_g2 as a quadratic in w
        c=[0,0,0]
        for a,b,z in ((f,g,1),(f2,g2,s)):
            A=(Fr(-1,a+1),Fr(1,a+2)); B=(Fr(-1,b+1),Fr(1,b+2)); c[0]+=z*A[0]*B[0]; c[1]+=z*(A[0]*B[1]+A[1]*B[0]); c[2]+=z*A[1]*B[1]
        return c
    ev=lambda c: (q(c[2])*w+q(c[1]))*w+q(c[0])
    det=ev(poly(1,3,-1,2,2)); S=ev(poly(4,1,-1,3,2))*det.inv(); P=ev(poly(2,4,-1,3,3))*det.inv()
    D=sqrt(S.sq()-4*P); x1=(S-D)*q(Fr(1,2)); x2=(S+D)*q(Fr(1,2))
    M12=q(Fr(1,6))-S*q(Fr(1,5))+P*q(Fr(1,4)); j=lambda x: w*q(Fr(1,4))-(1+w*x)*q(Fr(1,3))+x*q(Fr(1,2))   # w*int t(t-x)(t-x3)
    J23,J13=j(x2),j(x1); c18=q(Fr(1,18)); x13=x1*x1.sq()
    K3=c18*(1-x13*J23*M12.inv()); K2=c18*(x2.sq()+x13*J23*(x2*-J13).inv())    # K3 is w^2 K_3
    return x1,x2,M12,J23,J13,K3,K2
def run(n,ne):
    g=np.linspace(0,1.1271,n+1); w=I(g[:-1],g[1:]); x1,x2,M12,J23,J13,K3,K2=setup(w); m2=x2*q(Fr(2,3)); t23=q(Fr(2,3)); c={}
    c['(0) M12>0']=M12.l; c['(0) J23>0']=J23.l; c['(0) J13<0']=-J13.h; c['(0) x1>0']=x1.l; c['(0) m2>4x1/3']=(m2-q(Fr(4,3))*x1).l
    c['(0) x2>9x1/4']=(x2-q(Fr(9,4))*x1).l
    c['(0) K2<(m2-x1)x2/3']=((m2-x1)*x2*q(Fr(1,3))-K2).l
    c['(i) K3>(x2-m3)m3']=(K3-(w*x2-t23)*t23).l
    c['(ii) (x3-m2)(m2-4x1/3)>K2']=((1-w*m2)*(m2-q(Fr(4,3))*x1)-w*K2).l
    K3=I(np.maximum(K3.l,0),np.maximum(K3.h,0))     # from here on max(K3,0)
    c['(iii) eps<=x1/2']=((t23-w*m2)+K3*q(Fr(3,2))-w*K2*(m2-x1).inv()).l
    r=[]
    for k in range(ne):
        a=Fr(1,2)+Fr(1,6)*Fr(k,ne); b=Fr(1,2)+Fr(1,6)*Fr(k+1,ne); eps=x1*I(q(a).l,q(b).h); r.append(((t23-w*m2)+K3*(t23-w*eps).inv()-w*K2*(m2-2*eps).inv()).l)
    c['(iii) eps in [x1/2,2x1/3]']=np.min(r,axis=0)
    for k,v in c.items(): i=v.argmin(); print('%-32s lower bound %.5f at w in [%.4f,%.4f]'%(k,v[i],g[i],g[i+1])); 
    assert all((v>0).all() for v in c.values()); print('all inequalities verified on 0 <= w <= 1.1271 >= 10/(5+sqrt 15) =',10/(5+15**.5))
if __name__=='__main__': run(40000,60)
