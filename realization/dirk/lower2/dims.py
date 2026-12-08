"""dims.py KMAX FILE...   both ends of stored DIRK methods, from the definitions (floating point with many digits) [N].
F_k = F_(k-1) + A F_(k-1) + C F_(k-1) + <A C^(k-1) eta - C^k eta/k>.  Right end: the reflected tableau (needs h = bA-b(1-C) = 0; max|h| is printed).
Printed for each end: dims F_1..F_KMAX; for each stage its node, whether a_ii = 0, and its order (largest k such that it is not a pivot of F_k);
K_k(m) = rows on the stages 2..m, orthogonal to F_k, that act as 0 on V_k = tP_(k-1): the table lists, for each k, the stages m where dim K_k(m) grows.
Pivoting here is by first position (needed for pivots), so the tolerance matters: the smallest accepted and largest rejected entries are printed."""
import sys, os
from mpmath import mp, mpf
mp.dps=int(os.environ.get('DPS','130'))
TOL=mpf(10)**(-int(os.environ.get('DIG','45')))
gap=[mpf(1),mpf(0)]
def first(v):
    m=max(abs(x) for x in v)
    for i,x in enumerate(v):
        if abs(x)>TOL*max(m,1): return i,m
    return None,m
class Ech:                      # echelon basis by first nonzero position
    def __init__(s): s.B={}
    def red(s,v):
        v=list(v); m=max(abs(x) for x in v)
        if m==0: return None
        v=[x/m for x in v]
        for i in range(len(v)):
            if abs(v[i])<=TOL:
                gap[1]=max(gap[1],abs(v[i])); v[i]=mpf(0); continue
            if i in s.B:
                k=v[i]; w=s.B[i]; v=[x-k*y if y else x for x,y in zip(v,w)]; v[i]=mpf(0)
            else:
                gap[0]=min(gap[0],abs(v[i])); return i,v
        return None
    def add(s,v):
        r=s.red(v)
        if r is None: return None
        i,v=r; k=v[i]; s.B[i]=[x/k for x in v]; return s.B[i]
def load(fn):
    a={}; b={}
    for l in open(fn):
        t=l.split()
        if not t or t[0][0]=='#': continue
        if t[0]=='a': a[int(t[1])-1,int(t[2])-1]=mpf(t[3])
        elif t[0]=='b': b[int(t[1])-1]=mpf(t[2])
    n=max(b)+1; return [[a.get((i,j),mpf(0)) for j in range(n)] for i in range(n)],[b.get(i,mpf(0)) for i in range(n)],n
def spaces(A,c,eta,kmax):
    n=len(c); mulA=lambda v:[mp.fdot((A[i][j],v[j]) for j in range(i+1) if A[i][j]!=0) for i in range(n)]
    E=Ech(); new=[]; dims=[]; piv={}; bases={}
    for k in range(1,kmax+1):
        x=[eta[i]*c[i]**(k-1) for i in range(n)]; y=mulA(x); cand=[[y[i]-c[i]*x[i]/k for i in range(n)]]
        if max(abs(t) for t in cand[0])<mpf(10)**(-60): cand=[]
        for v in new: cand+=[mulA(v),[c[i]*v[i] for i in range(n)]]
        new=[]
        for v in cand:
            w=E.add(v)
            if w is not None: new.append(w)
        dims.append(len(E.B)); piv[k]=sorted(E.B); bases[k]={i:E.B[i] for i in E.B}
    return dims,piv,bases
def rows(basis,n,o=1):     # for each nonpivot stage i >= o the row ending at i, orthogonal to the basis, with entries at pivots and i
    out={}; P=sorted(basis)
    for i in range(o,n):
        if i in basis: continue
        r=[mpf(0)]*n; r[i]=mpf(1)
        # solve r.f_j=0 for pivots j<i, from the last to the first
        for j in reversed([q for q in P if q<i]):
            f=basis[j]; r[j]=-mp.fdot((r[l],f[l]) for l in range(j+1,i+1) if r[l]!=0)
        out[i]=r
    return out
def rankgrow(vecs):
    """vecs: list of (label, vector); labels where the rank does not grow"""
    B=[]; bad=[]
    for lab,v in vecs:
        m=max(abs(x) for x in v)
        if m<mpf(10)**(-50): bad.append(lab); continue      # the row acts as 0 up to rounding
        v=[x/m for x in v]
        for j,w in B: k=v[j]; v=[x-k*y for x,y in zip(v,w)]
        m=max(abs(x) for x in v)
        if m<mpf(10)**(-30): bad.append(lab); continue
        j=max(range(len(v)),key=lambda i:abs(v[i])); k=v[j]; B.append((j,[x/k for x in v]))
    return bad,len(B)
def end(A,c,eta,kmax,verbose=True):
    n=len(c); gap[0],gap[1]=mpf(1),mpf(0)
    dims,piv,bas=spaces(A,c,eta,kmax)
    print('   dims F_1..',dims,'gap 1e%d/1e%s'%(int(mp.log10(gap[0])),int(mp.log10(gap[1])) if gap[1] else None))
    if not verbose: return
    order=[None]*n
    for i in range(n):
        o=0
        for k in range(1,kmax+1):
            if i not in piv[k]: o=k
        order[i]=o
    print('   stage:order'+('(* a_ii != 0)')+':node ',' '.join('%d:%s%s:%s'%(i+1,order[i] if order[i]<kmax else '>=%d'%kmax,'*' if abs(A[i][i])>mpf(10)**-60 else '',mp.nstr(c[i],4)) for i in range(min(n,26))))
    for k in range(3,kmax+1):
        R=rows(bas[k],n)
        bad,rk=rankgrow([(i+1,[mp.fdot((r[l],eta[l]*c[l]**j) for l in range(n) if r[l]!=0) for j in range(1,k+1)]) for i,r in sorted(R.items())])
        # stage at which the rank is k
        print('   k=%d: first stages not in Piv F_k %s; dim K_k grows at %s'%(k,[i+1 for i in sorted(R)][:9],bad[:8]))
if __name__=='__main__':
    km=int(sys.argv[1]); vb=os.environ.get('VERB','1')=='1'
    for fn in sys.argv[2:]:
        A,b,n=load(fn); c=[mp.fsum(A[i]) for i in range(n)]
        h=max(abs(mp.fsum(b[i]*A[i][j] for i in range(n))-b[j]*(1-c[j])) for j in range(n))
        print(os.path.basename(fn),n,'stages  max|h| %s'%mp.nstr(h,3))
        print('  left '); end(A,c,[mpf(1)]*n,km,vb)
        print('  right'); end([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[1-c[n-1-i] for i in range(n)],[b[n-1-i] for i in range(n)],km,vb); sys.stdout.flush()
