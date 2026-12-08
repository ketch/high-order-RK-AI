"""Statements of nonneg/order6/NOTES.md that do not assume nine stages, tested on stored nonnegative methods of order >= 6 (own order conditions, 80 digits).
Run: python3 methods_controls.py"""
from mpmath import mp, mpf
from fractions import Fraction
import glob, itertools, os
mp.dps=80; TOL=mpf(10)**-35; D='../../nonneg/construct/methods/'
def load(f):
    E={}
    for l in open(f):
        t=l.split()
        if t and t[0] in 'ab' and not l.startswith('#'): q=Fraction(t[-1]); E[tuple(map(int,t[1:-1]))]=mpf(q.numerator)/q.denominator
    s=max(k[0] for k in E); return s,[[E.get((i,j),mpf(0)) for j in range(1,s+1)] for i in range(1,s+1)],[E.get((i,),mpf(0)) for i in range(1,s+1)]
TR={1:[()]}
for n in range(2,7):
    S=set()
    def rec(m,cur):
        if m==0: S.add(tuple(sorted(cur))); return
        for k in range(1,m+1):
            for t in TR[k]: rec(m-k,cur+[t])
    rec(n-1,[]); TR[n]=sorted(S)
assert [len(TR[n]) for n in range(1,7)]==[1,1,2,4,9,20]
size=lambda t:1+sum(map(size,t))
def dens(t):
    r=size(t)
    for c in t: r*=dens(c)
    return r
for f in sorted(glob.glob(D+'*.txt')):
    p=int(os.path.basename(f).split('_')[1][1:])
    if p<6 or os.path.getsize(f)>400000: continue
    s,A,b=load(f); R=range(s); mv=lambda v:[mp.fsum(A[i][k]*v[k] for k in range(i)) for i in R]; vm=lambda w:[mp.fsum(w[i]*A[i][k] for i in R) for k in R]; dot=lambda a,b_:mp.fsum(x*y for x,y in zip(a,b_))
    one=[mpf(1)]*s; c=mv(one); P=lambda k:[x**k for x in c]; mul=lambda a,d:[x*y for x,y in zip(a,d)]; phi={}
    def ph(t):
        if t not in phi:
            v=one
            for u in t: v=mul(v,mv(ph(u)))
            phi[t]=v
        return phi[t]
    assert max(abs(dens(t)*dot(b,ph(t))-1) for n in TR for t in TR[n])<TOL and min(map(min,A))>=0 and min(b)>=0 and min(c[1:])>0
    be=vm(b); ga=vm(be); bp=vm(mul(b,c)); d=lambda v,q:[a-x**q/q for a,x in zip(v,c)]; z=d(mv(c),2); y=mv(z); u=d(mv(P(2)),3); v=d(mv(P(3)),4)
    U0=[j for j in R if j and b[j]>0]; U1=[j for j in R if j and be[j]>0]; W=sorted(set(U0)|set(U1)); S1=[j for j in R if abs(z[j])>TOL]; N2=[j for j in R if j and j not in S1]; RR=[j for j in W if j not in U0]; ok=[]
    ok.append(all(abs(z[j])<TOL for j in W) and all(abs(y[j])<TOL for j in U0))
    L=[dot(mul(b,P(j)),q) for j in range(3) for q in (u,y)]+[dot(mul(b,P(j)),v) for j in range(2)]+[dot(mul(be,P(j)),q) for j in range(2) for q in (u,y)]+[dot(be,v),dot(bp,u),dot(bp,y),dot(ga,z),dot(mul(ga,c),z),dot(ga,u),dot(ga,y)]
    ok.append(max(map(abs,L))<TOL)                                        # the list of conditions of Section 1
    h={}                                                                   # measure on the nodes
    for j in R: k=mp.nstr(c[j],30); h[k]=h.get(k,0)+be[j]-b[j]*(1-c[j])
    atoms=[k for k in h if abs(h[k])>TOL]; ok.append(all(abs(sum(h[k]*mpf(k)**q for k in h))<mpf(10)**-25 for q in range(5)) and (not atoms or len(atoms)>=6))
    nod=lambda S:len({mp.nstr(c[j],30) for j in S}); ok.append(W[0] in RR and nod(U0)>=3 and len(W)>=6)
    for i in W:                                                            # mean and variance form, c <= 2E
        w=[A[i][k]*c[k] for k in R]; m=mp.fsum(w); E=dot(w,c)/m; Q=dot(w,P(2))/m; ok.append(abs(u[i]-c[i]**2/2*(E-2*c[i]/3))<TOL and abs(v[i]-c[i]**2/2*(Q-c[i]**2/2))<TOL and c[i]<=2*E)
    x0=[c[j] for j in U0]; ok.append(min(x0)<=(6-mp.sqrt(6))/10 and max(x0)>=(5+mp.sqrt(15))/10)
    extra=''
    if len(S1)==1: ok.append(all(abs(q[1])<TOL for q in (b,be,ga,vm(ga))) and W[0]>=4); extra='S1 = {2}: W starts at stage %d'%(W[0]+1)
    if len(S1)==2 and W==N2: o=S1[1]; ok.append(z[o]>0 and abs(c[1]-c[o])<TOL and min(ga[1],ga[o])>0 and max(abs(y[j]) for j in W)>TOL); extra='|S1| = 2, W = N2: c_2 = c_o, z_o > 0, gamma > 0 and y != 0 on W confirmed'
    if len(U0)==4 and nod(U0)==4:
        q=[b[i]*u[i]*mp.fprod(c[i]-c[k] for k in U0 if k!=i) for i in U0]; ok.append(max(q)-min(q)<TOL); extra+='; b_i u_i Pi_i constant on U_0'
    if len(U0)==3:
        x=sorted((c[j],j) for j in U0); JJ=lambda a,b_:mpf(1)/4-(a+b_)/3+a*b_/2; K=[]
        for q in range(3):
            i=x[q][1]; a,b_=[x[k][0] for k in range(3) if k!=q]; K.append(x[q][0]*JJ(a,b_)*2*v[i]/x[q][0]**2)
        ok.append(max(K)-min(K)<TOL and any(A[x[2][1]][k]>0 and c[k]>x[1][0] for k in R)); extra+='; three stages in U_0: V relation holds, row x3 uses a node > x2'
    print(os.path.basename(f),'s',s,'|U_0|',len(U0),'|R|',len(RR),'|W|',len(W),'|S1|',len(S1),'all statements hold' if all(ok) else 'VIOLATED %s'%ok,extra); assert all(ok)
