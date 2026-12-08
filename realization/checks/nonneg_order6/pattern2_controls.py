"""Controls for pattern2.cpp. (1) Planted solutions: random (w,r,m,n) and order for which (1) and (3) hold, random admissible variances; the two equations (2) get right-hand
sides tau2, tau3 that make them true; pattern2 must keep the point. (2) The same conditions as a linear program in the coefficients a_ik (no means or variances): smallest
violation over random points. (3) The bound mu < 2.676 eps, exact. Usage: python3 pattern2_controls.py trials"""
import numpy as np, subprocess, sys, itertools, sympy as sp
from scipy.optimize import linprog
rng=np.random.default_rng(3)
t=sp.symbols('t'); D=1+2*(t-1)**2; f=sp.Poly(sp.expand(sp.Rational(1784,1000)*D-t*D-(t-sp.Rational(2,3))*(2-D)),t); assert f.count_roots(1,sp.Rational(3,2))==0 and f.eval(1)>0; print('(3) n_o < 1.784 eps, mu < 2.676 eps: exact')
NM=['f','mu','nu','x1','x2','x3']; ORD=[(0,)+p for p in itertools.permutations(range(1,6)) if p[0]==1 and p.index(2)<p.index(5)]; assert len(ORD)==12
def nodes(w,r,m,n):
    d=3*w*w-12*w+10; S=(4*w*w-15*w+12)/d; P=(6*w*w-20*w+15)/(5*d); q=np.sqrt(S*S-4*P); x=np.array([(S-q)/2,(S+q)/2,1/w]); e=r*x[0]; return x,np.array([e,m*e,n*x[1],*x])
kept=lost=0; viol=[]; J=lambda a,b: .25-(a+b)/3+a*b/2
for trial in range(int(sys.argv[1])):
    w=rng.random()*1.127+1e-3; w=min(w,1.127); r=.58+rng.random()*.0866; m=2.2+.476*rng.random(); n=1+rng.random()/2; c=int(rng.integers(12)); o=ORD[c]; x,v=nodes(w,r,m,n)
    if v[1]>x[1] or v[2]>1.5*max(v[k] for k in o[:o.index(2)]): continue
    V=[]; av=[]
    for i in range(3):
        N=np.sort(v[list(o[:o.index(3+i)])]); E=2*x[i]/3; av.append(N)
        if not N[0]<=E<=N[-1]: break
        k=min(max(np.searchsorted(N,E),1),len(N)-1); lo=(N[k]-E)*(E-N[k-1]); hi=(N[-1]-E)*(E-N[0]); V.append(lo+(hi-lo)*rng.choice([0,1,rng.random()]))
    if len(V)<3: continue
    T=[w*x[0]*J(x[1],x[2])*(V[0]-x[0]**2/18),w*x[1]*J(x[0],x[2])*(V[1]-x[1]**2/18),w*x[2]*J(x[0],x[1])*(V[2]-x[2]**2/18)]
    a=['./tmp/p2','1e7']+[repr(float(s)) for s in (w,r,m,n)]+[str(c),repr(float(T[1]-T[0])),repr(float(T[2]-T[0]))]; R=subprocess.run(a,capture_output=True,text=True).stdout.strip(); kept+=R=='KEPT'; lost+=R!='KEPT'
    if R!='KEPT': print('LOST',a,R)
    # linear program: rows in the scaled unknowns p_ik = a_ik c_k/(x_i^2/2), weights b from the nodes; violation of b v = b C v = 0 only
    b=np.linalg.solve(np.vander(x,3,increasing=True).T*x,1/np.arange(2,5)); L=[(i,c_) for i in range(3) for c_ in av[i]]; Ae=[[float(q[0]==i) for q in L]+[0] for i in range(3)]+[[q[1]/x[i]*1.5 if q[0]==i else 0 for q in L]+[0] for i in range(3)]
    G=np.array([[b[i]*x[i]**2/2*x[i]**j*s*s for i,s in L] for j in (0,1)]); h=np.array([b@x**4/4,b@x**5/4]); G=G/h[:,None]
    s=linprog(np.r_[np.zeros(len(L)),1],A_ub=np.r_[np.c_[G,[-1,-1]],np.c_[-G,[-1,-1]]],b_ub=[1,1,-1,-1],A_eq=Ae,b_eq=[1]*6)
    if s.status==0: viol.append((s.fun,c,w,r,m,n))
print('(1) planted kept',kept,'lost',lost); print('(2) linear programs',len(viol),'smallest relative violation %.4f, order %s, w r m n = %s'%(min(viol)[0],' '.join(NM[k] for k in ORD[min(viol)[1]]),np.round(min(viol)[2:],3))); assert lost==0
