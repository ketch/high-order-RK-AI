"""sample.py MODE P SEED SECONDS : random openings modulo P, built from the definitions (A, c, all words), one stage after the other. [M]
The order of a stage i is the largest k such that i is not a pivot of F_k. For a given node c the conditions 'order >= k' are linear in
(rho, a) = (dependence of the new entries of F_k on the old ones, new row of A); a random solution is taken. Every opening must be minimal
(the words span all columns). Uniqueness of polynomials is a property of the whole method and cannot be tested on an opening; where the proof
uses it (no two neighbors w_j = w_(j+1) = 0 for the first row), samples that violate it are skipped and counted.
MODE O2   dim F_4 = 4:  checks every statement of NOTES, Section 2, on every sample, and looks for stages that the proof excludes.
MODE O1   opening I, gamma, q_9 = 0:  L >= 1 stages of order >= 7, then one of order 6, then stages of order >= 7. NOTES, Section 3: Aq and Cq are 0
          before the stage of order 6, and Aq stays 0 for ever.
MODE O1c  control: a stage of order exactly 5 in place of the one of order 6, so d_6 = 8 and the hypotheses fail. Here Aq can start.
          (Two stages of order 6 after stage 9 never occurred: every further stage of order >= 6 had order >= 7.)"""
import sys,time,random
import numpy as np
from collections import Counter
mode,P,seed,T=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); rnd=random.Random(seed); t0=time.time()
def rref(M):
    M=np.array(M,dtype=np.int64)%P; r=0; piv=[]
    if M.size==0: return M[:0],piv
    for c in range(M.shape[1]):
        nz=np.nonzero(M[r:,c])[0]
        if len(nz)==0: continue
        p=r+nz[0]
        if p!=r: M[[r,p]]=M[[p,r]]
        M[r]=M[r]*pow(int(M[r,c]),-1,P)%P; f=M[:,c].copy(); f[r]=0; M=(M-np.outer(f,M[r]))%P; piv.append(c); r+=1
        if r==M.shape[0]: break
    return M[:r],piv
def null(M,n):
    R,piv=rref(M) if len(M) else (np.zeros((0,n),np.int64),[]); free=[j for j in range(n) if j not in piv]; N=np.zeros((len(free),n),np.int64)
    for a,j in enumerate(free):
        N[a,j]=1
        for i,p in enumerate(piv): N[a,p]=-R[i,j]%P
    return N
rank=lambda M: len(rref(M)[1]) if len(M) else 0
class Tab:
    def __init__(s,A=None,c=None): s.A=np.zeros((1,1),np.int64) if A is None else A; s.c=np.zeros(1,np.int64) if c is None else c; s.m=len(s.c); s.F={0:np.zeros((0,s.m),np.int64),1:np.zeros((0,s.m),np.int64)}; s.pw=[np.ones(s.m,np.int64)]
    def pow(s,j):
        while len(s.pw)<=j: s.pw.append(s.pw[-1]*s.c%P)
        return s.pw[j]
    def res(s,j): return (j*(s.A@s.pow(j-1))-s.pow(j))%P
    def Fk(s,k):
        if k not in s.F: G=s.Fk(k-1); s.F[k]=rref(np.vstack([G,G@s.A.T%P,G*s.c%P,s.res(k)[None]]))[0]
        return s.F[k]
    def piv(s,k): return [i+1 for i in rref(s.Fk(k))[1]]
    def minimal(s):
        B=np.ones((1,s.m),np.int64)
        while True:
            R=rref(np.vstack([B,B@s.A.T%P,B*s.c%P]))[0]
            if len(R)==len(B): return len(R)==s.m
            B=R
    def R(s,k,m): # rows on 2..m orthogonal to F_k
        N=null(s.Fk(k)[:,1:m],m-1); return np.hstack([np.zeros((len(N),1),np.int64),N]).astype(np.int64)
    def act(s,rows,k): m=rows.shape[1]; return np.array([[int(r@s.pow(j)[:m]%P) for j in range(1,k+1)] for r in rows]).reshape(len(rows),k)
    def K(s,k,m): R=s.R(k,m); return len(R)-rank(s.act(R,k))
    def U(s,k,m): return null(s.act(s.R(k,m),k),k)           # polynomials (coefficients of t..t^k)
    def column(s,f,k,m): # the column of E_k with the polynomial f that vanishes on 1..m (needs F_k exhausted at m)
        y=sum(int(a)*s.pow(j+1) for j,a in enumerate(f))%P; R,pv=rref(s.Fk(k))
        for i,p in enumerate(pv): y=(y-y[p]*R[i])%P
        assert not y[:m].any(); return y
    def ext(s,k,c,extra=()):
        """all (rho,a) for a stage with node c and order >= k; extra: columns (y, f) of E_k that must be 0 at the new stage"""
        m=s.m; G=s.Fk(k-1); M=[]; z=np.zeros(m,np.int64)
        for x in G: M.append(np.concatenate([-(s.A@x),x,[0]])); M.append(np.concatenate([c*x-s.c*x,z,[0]]))
        for j in range(2,k+1): M.append(np.concatenate([-s.res(j),j*s.pow(j-1),[pow(c,j,P)]]))
        M.append(np.concatenate([z,s.pow(0),[c]])); M.append(np.concatenate([np.eye(1,m,0,dtype=np.int64)[0],z,[0]]))
        for y,f in extra: M.append(np.concatenate([y-sum(int(a)*s.pow(j+1) for j,a in enumerate(f)),z,[-sum(int(a)*pow(c,j+1,P) for j,a in enumerate(f))]]))
        R,pv=rref(M)
        if pv and pv[-1]==2*m: return None
        x=np.zeros(2*m,np.int64)
        for i,p in enumerate(pv): x[p]=R[i,-1]
        return x,null(R[:,:-1],2*m)
    def add(s,k,c,extra=(),exact=False):
        S=s.ext(k,c,extra)
        if S is None: return None
        x,N=S
        if len(N): x=(x+np.array([rnd.randrange(P) for _ in N])@N)%P
        A=np.zeros((s.m+1,s.m+1),np.int64); A[:-1,:-1]=s.A; A[-1,:-1]=x[s.m:]; t=Tab(A,np.append(s.c,c))
        if not t.minimal(): return None
        assert s.m+1 not in t.piv(k)
        return None if exact and s.m+1 not in t.piv(k+1) else t
    def step(s,k,extra=(),exact=True,tries=1):
        for _ in range(tries):
            for c in rnd.sample(range(P),P):
                t=s.add(k,c,extra,exact)
                if t is not None: return t
        return None
def build(orders):
    s=Tab(); s=s.add(1,rnd.randrange(1,P))
    for k in orders:
        if s is None: return None
        s=s.step(k)
    return s
I=lambda n,x,k:[pow(x,j+n,P)*pow(int(np.prod([(j+i) for i in range(1,n+1)])),-1,P)%P for j in range(1,k+1)]   # n-fold integral from 0 to x of t^j
prop=lambda a,b: rank([a,b])==1
cnt=Counter(); far=Counter()
if mode=='O2':
    while time.time()-t0<T:
        o=rnd.choice([(2,3,3)]*4+[(2,2,3)]*4+[(3,2,3),(3,3,2),(2,3,2)]); s=build(o+(4,5))
        if s is None or len(s.Fk(4))!=4 or len(s.Fk(5))!=5: cnt['no stage 7']+=1; continue
        w=s.act(s.R(4,6),4)[0]
        if any(w[j]==w[j+1]==0 for j in range(3)): cnt['skipped: two neighbors w_j = w_(j+1) = 0']+=1; continue
        cnt['stage 7, d_3=%d'%len(s.Fk(3))]+=1
        for c in rnd.sample(range(P),P):
            t=s.add(5,c)
            if t is not None: break
        else: cnt['  no stage 8 of order >= 5']+=1; continue
        x=int(t.c[7]); cnt['stage 8 of order >= 5']+=1
        assert int(t.c[6])==x!=0 and 8 not in t.piv(6) and 8 in t.piv(7)
        assert prop(t.act(t.R(4,6),4)[0],I(2,x,4)) and prop(t.act(t.R(5,7),5)[0],I(1,x,5)) and prop(t.act(t.R(6,8),6)[0],I(0,x,6)) and t.K(4,8)==0
        if any(t.add(6,c) is not None for c in range(P)): cnt['EXCLUDED: stage 9 of order 6']+=1
        for _ in range(8):                                       # several continuations of the same eight stages
            if time.time()-t0>T: break
            u=t.step(5)
            if u is None: cnt['  no stage 9']+=1; continue
            cnt['stage 9 of order 5']+=1; assert u.K(5,9)==0
            if any(u.add(7,c) is not None for c in range(P)): cnt['EXCLUDED: stage 10 of order 7']+=1
            v=u.step(6)
            if v is None: cnt['  no stage 10']+=1; continue
            cnt['stage 10 of order 6']+=1; assert v.piv(7)==list(range(2,11)) and [v.K(5,10),v.K(6,10)]==[0,0]
            for c11 in range(P):                                 # all nodes of the stages 11, 12, then 13..16 (one random solution each)
                n=v.add(7,c11)
                if n is None: continue
                cnt['stage 11 of order >= 7']+=1; assert n.K(6,11)==0 and n.K(7,11)==0 and 11 in n.piv(8)
                if any(n.add(8,c) is not None for c in range(P)): cnt['EXCLUDED: stage 12 of order 8']+=1
                for c12 in range(P):
                    m=n.add(7,c12)
                    if m is None: continue
                    cnt['stage 12 of order 7']+=1; assert len(m.Fk(8))==11 and m.K(7,12)==0
                    if m.K(6,12): # must be the case that Lemma 2 excludes: dim Q_2(v0) <= 5
                        v0=m.U(5,12); assert len(v0)==1; v0=[int(a) for a in v0[0]]
                        Jf=lambda f:[0]+[a*pow(i+2,-1,P)%P for i,a in enumerate(f)]; tf=lambda f:[0]+f; pad=lambda f:f+[0]*(7-len(f))
                        assert rank([pad(f) for f in (v0,tf(v0),tf(tf(v0)),Jf(v0),tf(Jf(v0)),Jf(Jf(v0)))])<=5; cnt['  not continued: dim Q_2(v0) <= 5 (Lemma 2)']+=1; continue
                    L=[m]
                    for i,k in ((13,8),(14,8),(15,9),(16,9)):
                        if i==14 and any(x.add(9,c) is not None for x in L for c in range(P)): cnt['EXCLUDED: stage 14 of order 9']+=1
                        L=[y for x in L for c in range(P) for y in [x.add(k,c)] if y is not None][:6]
                        if not L: break
                        cnt['stage %d of order >= %d'%(i,k)]+=len(L)
else:

    while time.time()-t0<T:
        s=build((2,3,4,4,5))
        if s is None: cnt['no stage 7']+=1; continue
        x=int(s.c[3]); w=s.act(s.R(3,4),3)[0]
        if any(w[j]==w[j+1]==0 for j in range(2)): cnt['skipped: two neighbors w_j = w_(j+1) = 0']+=1; continue
        assert x==int(s.c[4])!=0; U=s.U(4,7); assert len(U)==1; q=[0,x*x%P,-2*x%P,1]
        if rank([U[0],q])!=1: cnt['opening II']+=1; continue
        cnt['opening I, stage 7']+=1; y=s.column(q,4,7); s=s.step(5,[(y,q)])
        if s is None: continue
        cnt['stage 8, gamma']+=1; s=s.step(6,[(s.column(q,4,7),q)])
        if s is None: continue
        cnt['stage 9 of order 6, q_9 = 0']+=1; assert len(s.Fk(6))==7 and rank([s.act(s.R(6,9),6)[0],[1,0,0,0,0,0]])==1
        L=rnd.randrange(1,6); ok=True
        for _ in range(L):
            n=None
            for c in [0]*rnd.randrange(2)+rnd.sample(range(P),P):                                # node 0 is preferred in half of the cases
                n=s.add(7,c)
                if n is not None: break
            if n is None: break
            s=n
        tau=[]
        for _ in range(1):
            n=None
            for c in rnd.sample(range(P),P):
                n=s.add(5 if mode=='O1c' else 6,c,(),True)
                if n is not None: break
            if n is None: ok=False; break
            s=n; tau.append(s.m)
        if not ok: cnt['no such stage']+=1; continue
        for _ in range(6):
            n=None
            for c in rnd.sample([0,x]*3+list(range(P)),P):
                n=s.add(7,c)
                if n is not None: break
            if n is None: break
            s=n
        y=s.column(q,4,9); Ay=s.A@y%P; Cy=s.c*y%P; t=tau[0]; assert len(s.Fk(7))==9 or mode=='O1c'
        cnt['complete samples']+=1; cnt['  with q != 0 before the stage of order 6']+=int(y[:t-1].any()); cnt['  with q != 0 somewhere']+=int(y.any()); cnt['  with q != 0 at a nonzero node']+=int(Cy.any())
        assert not Ay[:t-1].any() and not Cy[:t-1].any(); cnt['  with Aq != 0 somewhere']+=int(Ay.any()); far[s.m]+=1
        if mode=='O1': assert not Ay.any()
print('mode',mode,'P =',P,'seed',seed)
for a,b in cnt.items(): print('  %-50s %d'%(a,b))
if far: print('   number of stages of the samples:',dict(sorted(far.items())))
print('  all asserts passed')
