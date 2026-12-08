"""ineq_check.py FILE STAGES ORDER [KMAX]
Own numerical test of Lemma 2, Theorem 1 and OTHER_ORDERS.md on a stored method, from the definitions.
Fixed-point integers (SH bits) in numpy object arrays. A formal forest value is the vector
(stage values | coefficients of its polynomial); En_k: first part; Fn_k: combinations with polynomial 0."""
import sys, numpy as np
from mpmath import mp, mpf
mp.dps=140; SH=400; ONE=1<<SH
fn,n,p=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); KM=int(sys.argv[4]) if len(sys.argv)>4 else p-3
fx=lambda x:int(mp.nint(mpf(x)*mpf(2)**SH))
A=np.array([[0]*n for _ in range(n)],dtype=object); b=np.array([0]*n,dtype=object)
for l in open(fn):
    t=l.split()
    if not t or t[0][0]=='#': continue
    if t[0]=='a': A[int(t[1])-1,int(t[2])-1]=fx(t[3])
    elif t[0]=='b': b[int(t[1])-1]=fx(t[2])
DIG=int(float(__import__('os').environ.get('DIG','28'))); TOL=int(mpf(10)**-DIG*mpf(2)**SH)
c=np.array([sum(A[i]) for i in range(n)],dtype=object)
mulv=lambda x,y:(x*y)>>SH
amax=lambda v:max(abs(x) for x in v)
def nrm(v):
    m=amax(v); return v if m==0 else np.array([(x<<SH)//m for x in v],dtype=object)
MINP=[ONE]       # smallest accepted pivot, largest rejected one: the gap shows how safe the ranks are
MAXR=[0]
def reduce(v,B):
    for j,w in B:
        if v[j]: v=v-((w*v[j])>>SH)
    return v
def extend(B,V):
    for v in V:
        if amax(v)<=TOL: continue        # rounding noise (a product that is 0)
        v=nrm(v)
        v=reduce(v,B); v=reduce(v,B); m=amax(v)
        if m<=TOL: MAXR[0]=max(MAXR[0],m); continue
        MINP[0]=min(MINP[0],m)
        j=max(range(len(v)),key=lambda i:abs(v[i])); v=np.array([(x<<SH)//v[j] for x in v],dtype=object); B.append((j,v))
    return B
rk=lambda V:len(extend([],V))
D=KM+1
def AJ(v):
    s=v[:n]; w=[int(sum(A[i,:i]*s[:i]))>>SH if i else 0 for i in range(n)]
    q=[0]+[v[n+j]//(j+1) for j in range(D-1)]
    return np.array(w+q,dtype=object)
def mul(v,w):
    q=[0]*D
    for i in range(D):
        if v[n+i]:
            for j in range(D-i):
                if w[n+j]: q[i+j]+=(v[n+i]*w[n+j])>>SH
    return np.array(list(mulv(v[:n],w[:n]))+q,dtype=object)
def null(M):     # combinations of the rows of M (list of vectors) that vanish
    m=len(M); R=[np.array(list(M[i])+[ONE if i==j else 0 for j in range(m)],dtype=object) for i in range(m)]; w=len(M[0])
    used=[]; out=[]
    rows=R
    for col in range(w):
        i=max(range(len(rows)),key=lambda i:abs(rows[i][col])) if rows else None
        if i is None or abs(rows[i][col])<=TOL: continue
        pv=rows.pop(i); rows=[r-np.array([(x*((r[col]<<SH)//pv[col]))>>SH for x in pv],dtype=object) for r in rows]
    return [r[w:] for r in rows]
def defects(E):
    if not E: return []
    return [sum(((v[:n]*k)>>SH) for k,v in zip(y,E)) for y in null([v[n:] for v in E])]
one=np.array([ONE]*n+[ONE]+[0]*(D-1),dtype=object); Cv=np.array(list(c)+[0,ONE]+[0]*(D-2),dtype=object)
def grow(forest,kmax):
    L=[[(0,one)]]; L=[extend([],[one])]
    for k in range(1,kmax+1):
        B=list(L[-1]); V=[v for _,v in L[-1]]
        new=[AJ(v) for v in V]+[mul(Cv,v) for v in V]
        if forest:
            for i in range(2,k//2+1): new+=[mul(v,w) for _,v in L[i] for _,w in L[k-i]]
        L.append(extend(B,new))
    return L
W=grow(False,min(KM,p-1)); G=grow(True,KM)
E=[rk([v[:n] for _,v in L]) for L in W]; F=[rk(defects([v for _,v in L])) for L in W]
FnV=[defects([v for _,v in L]) for L in G]; En=[rk([v[:n] for _,v in L]) for L in G]; Fn=[rk(V) for V in FnV]
# rows: hat-E_k spanned by b w; weight polynomial: A -> int_t^1, C -> t
def RA(v):
    s=v[:n]; w=[int(sum(A[j+1:,j]*s[j+1:]))>>SH if j<n-1 else 0 for j in range(n)]
    q=[0]+[v[n+j]//(j+1) for j in range(D-1)]; r=[-x for x in q]; r[0]+=sum(q)
    return np.array(w+r,dtype=object)
H=[extend([],[np.array(list(b)+[ONE]+[0]*(D-1),dtype=object)])]
for k in range(1,min(KM,p//2+1)+1):
    V=[v for _,v in H[-1]]; H.append(extend(list(H[-1]),[RA(v) for v in V]+[mul(Cv,v) for v in V]))
hF=[rk(defects([v for _,v in L])) for L in H]
d=mulv(A.dot(c)>>SH,np.array([ONE]*n,dtype=object))-mulv(c,c)//2; u=(A.dot(d))>>SH
sd=[i+1 for i in range(n) if abs(d[i])>TOL]; su=[i+1 for i in range(n) if abs(u[i])>TOL]
q=p//2; m=n-(5*q-11 if p%2==0 else 5*q-8)
print(fn.split('/')[-1],'n',n,'p',p,'extra stages m',m); print(' supp d',sd,' supp u',su,' b*u = 0:',all(abs(x)<=TOL for x in mulv(b,u)))
print(' dim E ',E); print(' dim F ',F); print(' dim hF',hF); print(' dim En',En); print(' dim Fn',Fn)
print(' smallest accepted / largest rejected pivot: %.1e %.1e'%(mpf(MINP[0])/ONE,mpf(MAXR[0])/ONE))
Pi=[i for i in range(n) if i+1 not in sd and i+1 not in su]
zeta=[E[j]-rk([np.array([v[i-1] for i in su],dtype=object) for _,v in W[j]]) for j in range(len(W))]
print(' zeta',zeta)
for k in range(max(4,(p+1)//2),KM+1):
    hf=hF[p-1-k] if p-1-k<len(hF) else None
    if hf is None: continue
    r=rk([np.array([v[i] for i in Pi],dtype=object) for v in FnV[k]]); e=k-3
    l1=En[k]<=n-hf; l2=Fn[k]<=En[k]-(p+1-k)
    sharp=Fn[k]-(1+E[e]-zeta[e]); act=n-hf-(p+1-k)-(1+E[e]-zeta[e]); gen=zeta[e]-(q-7)+m; rng=(k>=7 and q<k<=p-5)
    print(' k %2d: dimEn<=n-dim hF_%d %s (%d<=%d); dimFn<=dimEn-%d %s; rank of Fn on Pi %d <= %d (dim Fn) <= %d (Lemma 2 with the dims of the method); OTHER_ORDERS bound %d %s %s'%(
      k,p-1-k,l1,En[k],n-hf,p+1-k,l2,r,sharp,act,gen,'in range' if rng else 'out of range','ok' if r<=min(sharp,act) and (r<=gen or not rng) else 'VIOLATION' if sd==[2] else '(hypothesis on d not satisfied)'))
