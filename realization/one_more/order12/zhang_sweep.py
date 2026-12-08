"""Numerical sweep (real solutions, double precision): openings of Zhang's type with G=<t,Ct>, stages 7..11, p=12 (NOTES.md, Section 7).
For a = c7/c on a grid: stage 9 (two curves), c from e in E_6, stage 10, then the remaining scalar equation G(a)=0; zeros by bisection.
For each zero: stage 11 and the distance of R = <phi9,phi10,phi11>^perp from the reflected openings of type A (I and II).
Run: python3 zhang_sweep.py amin amax npoints   (a=0 and a=1 excluded)"""
import numpy as np, sys
from numpy.polynomial import polynomial as P
from scipy.optimize import brentq, minimize
from reduced_num import Dw, gram, dL, tLv, null
k=np.arange(1,6.); ev=lambda r:r**k; evJ=lambda r:r**(k+1)/(k+1); one=np.ones(5); one4=np.array([1,1,1,1,0.]); e5=np.eye(5)[4]
def base(a,b):
    t7=10*a**3-15*a**4+6*a**5; z7=ev(a)-t7; Pa=evJ(a)/t7; phi=np.array([(1-a)/a,1,2,3,0])
    M=np.array([one4,phi,z7,Pa,e5]).T; s=np.linalg.solve(M,evJ(b)); t8=s[3]
    P1=(s[0]*one4+s[1]*phi+s[4]*e5)/((b-a)*t8); return t7,t8,z7,ev(b)-t8,Pa,P1
def bd(a):
    out=[]
    f=[6*a**3-18*a**2+16*a, -12*a**3+32*a**2-22*a-6, 6*a**3-15*a**2+8*a+5]   # in b, constant first
    r=P.polyroots(f)
    if np.isrealobj(r): out+=[(r[0],r[1],'s0'),(r[1],r[0],'s1')]
    # b=1/2: d from the rank condition (quadratic): use the minor q1 restricted to b=1/2 by fitting
    b=.5; t7,t8,z7,z8,Pa,P1=base(a,b)
    xs=np.cos(np.arange(9)*np.pi/8)*1.7+.35
    val=[np.linalg.det(np.array([z7,z8,Pa+(d-a)*P1,evJ(d)])[:,1:])/(d**3*(d-a)*(d-b)) for d in xs]
    c=P.polyfit(xs,val,2); r=P.polyroots(c)
    if np.isrealobj(r): out+=[(b,r[0],'h0'),(b,r[1],'h1')]
    return out
def stage(a,prev,Pa,P1,r):
    M=np.array(prev+[Pa+(r-a)*P1]).T; s,res,_,_=np.linalg.lstsq(M,evJ(r),rcond=None); return s[-1],np.abs(M@s-evJ(r)).max()
def Leq(c,r): return r*P.polyval(c*r,dL)
def solve_c(rs,ts):
    """c with rank [t, r t, r L(c r)] < 3"""
    w=np.cross(ts,np.array(rs)*np.array(ts)); co=[sum(w[i]*rs[i]**(m+1) for i in range(3))*dL[m] for m in range(6)]
    r=P.polyroots(co); return sorted(r[np.abs(r.imag)<1e-9].real)
def branches(a):
    """dict label -> (G, data)"""
    out={}
    for b,d,l in bd(a):
        t7,t8,z7,z8,Pa,P1=base(a,b); t9,er=stage(a,[z7,z8],Pa,P1,d)
        if er>1e-7*(1+abs(d)**6): continue
        z9=ev(d)-t9
        xs=np.cos(np.arange(12)*np.pi/11)*2+.3
        val=[np.linalg.det(np.array([z7,z8,z9,Pa+(x-a)*P1,evJ(x)]))/(x**2*(x-a)*(x-b)*(x-d)) for x in xs]
        c2=P.polyfit(xs,val,4); c2=np.trim_zeros(np.where(np.abs(c2)<1e-9*np.abs(c2).max(),0,c2),'b'); r=P.polyroots(c2) if len(c2)>1 else []
        r=sorted(x.real for x in np.atleast_1d(r) if abs(np.imag(x))<1e-9)
        for i,x in enumerate(r):
            t10,er=stage(a,[z7,z8,z9],Pa,P1,x)
            cs=solve_c([a,b,d],[t7,t8,t9])
            for j,c in enumerate(cs):
                A2=np.array([[t7,a*t7],[t8,b*t8]]); al=np.linalg.solve(A2,-np.array([Leq(c,a),Leq(c,b)]))
                G=t10*(al[0]+al[1]*x)+Leq(c,x)
                out[l,i,len(r),j,len(cs)]=(G,dict(a=a,b=b,d=d,x=x,c=c,t=(t7,t8,t9,t10),al=al,z=(z7,z8,z9,ev(x)-t10),Pa=Pa,P1=P1))
    return out
def finish(D):
    """possible stages 11 and the space R; returns list of (r11, misfit)"""
    a,c,al=D['a'],D['c'],D['al']; res=[]
    f=lambda r: (lambda s: s[0]*(al[0]+al[1]*r)+Leq(c,r))(stage(a,list(D['z']),D['Pa'],D['P1'],r))
    g=np.linspace(-2,4,1200); v=np.array([f(r) for r in g]); rr=[a,D['b'],D['d'],D['x']]
    for i in range(len(g)-1):
        if v[i]*v[i+1]<0:
            r=brentq(f,g[i],g[i+1]); 
            if abs(f(r))>1e-6 or min(abs(r-q) for q in rr+[0.])<1e-6: continue
            t=np.array(list(D['t'])+[stage(a,list(D['z']),D['Pa'],D['P1'],r)[0]]); nd=np.array(rr+[r])
            K,_=null(np.array([t,nd*t]),3); M=K.T@np.array([ (c*q)**k for q in nd])   # functionals of order 6 rows on degrees 1..5
            R,_=null(M,2); Rf=np.linalg.qr(gram@R)[0].T; res.append((r*c,misfit(Rf)))
    return res
def misfit(Rf):
    """local minima of the distance from the first reflected functional (types I, II) to R, refined; 0 is necessary for a method"""
    from math import comb
    from scipy.optimize import minimize_scalar, least_squares
    Q=np.eye(5)-Rf.T@Rf
    S=np.array([[ (-1)**(j-1)*comb(i,j-1) if j-1<=i else 0 for j in range(1,6)] for i in range(5)],float)
    def f1(cp): s=np.linalg.qr(np.array([Dw(1,cp),Dw(1,1.)]).T)[0]; return np.linalg.svd(Q@s)[1][-1]
    g=np.concatenate([np.linspace(-6,.995,700),np.linspace(1.005,6,300)]); v=np.array([f1(x) for x in g]); b1=[]
    for i in range(1,len(g)-1):
        if v[i]<v[i-1] and v[i]<=v[i+1]: b1.append(minimize_scalar(f1,bounds=(g[i-1],g[i+1]),method='bounded',options=dict(xatol=1e-13)).fun)
    def w(u):
        gg,r=u; t=10*r**3-15*r**4+6*r**5; x=S@((gg*r)**k-t*gg**k); return Q@(x/np.linalg.norm(x))
    b2=[]
    for gg in (.1,.3,.6,1.2,-.4):
        for r in (-.7,.2,.45,.75,1.3,2.):
            s=least_squares(w,[gg,r],xtol=1e-14,ftol=1e-14,gtol=1e-14)
            if abs(s.x[0])>1e-3 and abs(s.x[1])>1e-3 and abs(s.x[1]-1)>1e-3 and np.abs(s.x).max()<50: b2.append(np.linalg.norm(s.fun))
    return "I %.1e II %.1e"%(min(b1,default=9),min(b2,default=9))
if __name__=="__main__":
    LO,HI=float(sys.argv[1]),float(sys.argv[2])
    grid=np.concatenate([np.linspace(LO,HI,int(sys.argv[3]))])
    old=None;n=0
    for a0,a in zip(grid[:-1],grid[1:]):
        try: B=branches(a)
        except np.linalg.LinAlgError: old=None; continue
        if old:
            for key in B:
                if key in old and old[key][0]*B[key][0]<0:
                    try: r=brentq(lambda s:branches(s)[key][0],a0,a,xtol=1e-14)
                    except (KeyError,np.linalg.LinAlgError): continue
                    G,D=branches(r)[key]
                    if abs(G)>1e-6*(1+abs(old[key][0])): continue
                    if min(abs(D['x']-q) for q in (D['a'],D['b'],D['d']))<1e-5: continue
                    n+=1; print(n,key[0],"a %.6f b %.5f d %.5f r10 %.5f c %.5f"%(r,D['b'],D['d'],D['x'],D['c']),"stage 11: ",[(round(float(p),4),q) for p,q in finish(D)],flush=True)
        old=B
    print("solutions for stages 7..10:",n)
