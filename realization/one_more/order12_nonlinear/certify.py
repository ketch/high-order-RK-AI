"""Rigorous existence of an exact real zero of F1..F8 (hp.py) near the stored parameters.  Same formulas in complex ball arithmetic (python-flint, acb).
Let B_R = complex polydisc |x-x0| < R.  F is evaluated on B_R once: |F| <= M there, and no linear system in the construction is singular, so F is analytic.  For |x-x0| <= r < R (maximum norm), by Cauchy's estimate on the line
through x0 and x:  F(x) = F(x0) + F'(x0)(x-x0) + rem,  |rem| <= M (r/R)^2/(1-r/R).  F'(x0) e_j is enclosed by central differences with the same estimate.
If |Y F(x0)| + |I - Y F'(x0)| r + |Y| |rem| < r for a nonsingular real Y, then x -> x - Y F(x) maps the real box of radius r into itself (F is real for real x) and has a fixed point (Brouwer), which is a zero of F.
usage: python3 certify.py METHODFILE c11 """
import sys, re
import hp
from flint import arb, acb, arb_mat, acb_mat, ctx, fmpq
src=open('hp.py').read()
ns={}
body=src[src.index('def A_('):src.index('FREE=')]
body=body.replace('arb_mat','acb_mat').replace('isinstance(x,arb)','isinstance(x,acb)')
body=re.sub(r'(?<![A-Za-z_])arb\(','KK(',body)
# only the rows selected in real arithmetic are used: SEL is copied from hp, so no float conversion takes place here
head='import sys,numpy as np\nfrom flint import arb,acb,acb_mat,ctx,fmpq\nfrom math import factorial as ff\nfrom fastjoin_words import WORDS_ALL\nSEL={}\ndef KK(x): return x if isinstance(x,acb) else acb(arb(x))\n'
exec(head+body,ns)
FREE=[0,1,2,3,4,6,7,8]
ctx.dps=450
u=[l for l in open(sys.argv[1]) if l.startswith('# parameters u')][0].split('=')[1].split(); c11=arb(fmpq(*map(int,sys.argv[2].split('/')))); fixed=u[5]
u=hp.newton(u,c11,200); ctx.dps=450; u=[arb(x.str(215,radius=False)).mid() for x in u]; hp.F(u,c11)                  # fills SEL
ns['SEL'].update(hp.SEL); cF=ns['F']; C11=acb(c11)
def ball(x,r): return acb(arb(x.mid(),r),arb(0,r))
def ev(y): return cF(y,C11)[:8]
up=lambda z:(abs(z)).upper() if hasattr(abs(z),'upper') else abs(z).abs_upper()
def U(z): a=abs(z); return arb(a.mid()+a.rad())
R=arb('1e-90'); r=arb('1e-170'); de=arb('1e-190')
x0=[acb(x) for x in u]; B=list(x0)
for j in FREE: B[j]=ball(u[j],R)
FB=ev(B); M=[U(z) for z in FB]; print('R = 1e-90; |F_i| on the polydisc <=',[m.str(3,radius=False) for m in M])
F0=ev(x0); print('|F(x0)| <=',max(U(z) for z in F0).str(3,radius=False))
J=[[None]*8 for _ in range(8)]
for k,j in enumerate(FREE):
    y=list(x0);y[j]=x0[j]+acb(de);z=list(x0);z[j]=x0[j]-acb(de); p=ev(y);q=ev(z)
    for i in range(8): e=M[i]*(de/R)**2/(1-de/R)/de; J[i][k]=((p[i]-q[i])/(2*acb(de))).real+arb(0,(e.mid()+e.rad()))
JM=arb_mat(J); Y=JM.inv(); Y=arb_mat([[Y[i,k].mid() for k in range(8)] for i in range(8)]); assert not Y.det().contains(0)
E=Y*JM; tot=[]
for i in range(8):
    s=sum((abs(Y[i,k])*U(F0[k]) for k in range(8)),arb(0))+sum((abs(E[i,k]-int(i==k)) for k in range(8)),arb(0))*r+sum((abs(Y[i,k])*M[k] for k in range(8)),arb(0))*(r/R)**2/(1-r/R); tot.append(s); assert s<r
print('Krawczyk-type test passed: exact real zero within 1e-170 of x0; largest bound / r =',max(t/r for t in tot).str(3,radius=False))
# enclosures at the exact zero
v=list(u)
for j in FREE: v[j]=arb(u[j].mid(),r)
RR,A,b,c,t=hp.F(v,c11,True)
pairs=[(3,4),(5,6),(14,15)]; dm=min((abs(c[i]-c[j]).lower() if hasattr(arb,'lower') else (abs(c[i]-c[j]).mid()-abs(c[i]-c[j]).rad()),(j+1,i+1)) for i in range(19) for j in range(i) if (j,i) not in pairs)
print('smallest difference of nodes outside the three pairs',dm[0].str(5,radius=False),dm[1]); print('largest radius of an entry of A,b',max(x.rad() for w in A for x in w).str(3,radius=False),max(x.rad() for x in b).str(3,radius=False))
assert dm[0]>0
for i in range(11,19): assert not b[i].contains(0)
# gamma != 0 in  cL(c) = al t + be ct + ga h  on stages 5,7,8 and the 3 x 3 matrix is nonsingular
ccn=[arb(0)]*19; n=[arb(0)]*19; n[2],n[3],n[5]=arb(1),arb(-4),A[5][1]/A[2][1]; ccn=[x*x*y for x,y in zip(c,n)]; D=arb_mat([[t[i],c[i]*t[i],hp.dot(A[i],ccn)] for i in (4,6,7)]); assert not D.det().contains(0)
g=D.solve(arb_mat([[hp.pv(hp.TL,c[i])] for i in (4,6,7)]))[2,0]; print('det',D.det().str(5),'gamma',g.str(5)); assert not g.contains(0)
print('all intervals for the 7813 conditions contain 0:',end=' ')
from trees import build_trees
T=build_trees(12); ph={};ga={}; ok=True; w=arb(0)
for m in range(1,13):
    for i,tr in enumerate(T[m]):
        x=[arb(1)]*19; gg=m
        for ch in tr: x=[p*q for p,q in zip(x,ph[ch])]; gg*=ga[ch]
        ga[m,i]=gg
        if m<12: ph[m,i]=[hp.dot(rw,x) for rw in A]
        e=hp.dot(b,x)-arb(fmpq(1,gg)); ok&=bool(e.contains(0)); w=max(w,arb(abs(e).mid()+abs(e).rad()))
print(ok,'; all |residuals| <=',w.str(3,radius=False))
