"""stored.py FILE...  Stored methods (right end, and left end if it has d_9 <= 14): orders of the stages, kernels K_k(m), spaces U_k(m),
and the hypotheses of Proposition 5 and Proposition 4 (k = 6, 7) of the notes, one by one.  Own code, floating point with 120 digits.
F_k from the definition; leftmost pivots.  Order of stage i: largest k <= KM such that i is not a pivot of F_k."""
import sys, os
from mpmath import mp, mpf
mp.dps=120; TOL=mpf(10)**-28; KM=10
class Ech:
    def __init__(s): s.r={}; s.lo=mpf(1); s.hi=mpf(0)
    def add(s,v):
        n=max(abs(x) for x in v)
        if n<TOL: return None
        v=[x/n for x in v]
        for i in range(len(v)):
            if v[i]==0: continue
            if i in s.r:
                f=v[i]; w=s.r[i]; v=[a-f*b for a,b in zip(v,w)]; v[i]=mpf(0)
            elif abs(v[i])>TOL:
                s.lo=min(s.lo,abs(v[i])); f=v[i]; s.r[i]=[a/f for a in v]; return i
            else: s.hi=max(s.hi,abs(v[i])); v[i]=mpf(0)
        return None
def rank(V):
    M=[list(v) for v in V if max(map(abs,v))>TOL]; M=[[x/max(map(abs,v)) for x in v] for v in M]; r=0
    while M:
        b=max(((abs(x),i,j) for i,v in enumerate(M) for j,x in enumerate(v)),key=lambda z:z[0])
        if b[0]<TOL: break
        p=M.pop(b[1]); r+=1; M=[[a-v[b[2]]/p[b[2]]*c for a,c in zip(v,p)] for v in M]
    return r
def null(V,n):
    E=[]; piv=[]
    for v in V:
        m=max(map(abs,v)); 
        if m<TOL: continue
        v=[x/m for x in v]
        for p,w in zip(piv,E): v=[a-v[p]*b for a,b in zip(v,w)]
        j=max(range(n),key=lambda i:abs(v[i]))
        if abs(v[j])<TOL: continue
        v=[x/v[j] for x in v]; E=[[a-w[j]*b for a,b in zip(w,v)] for w in E]; E.append(v); piv.append(j)
    out=[]
    for f in range(n):
        if f in piv: continue
        x=[mpf(0)]*n; x[f]=mpf(1)
        for p,w in zip(piv,E): x[p]=-w[f]
        out.append(x)
    return out
def end(name,A,c,eta):
    n=len(c); mA=lambda v:[mp.fdot((A[i][j],v[j]) for j in range(i) if A[i][j]!=0) for i in range(n)]
    E=Ech(); new=[]; piv={1:set()}
    Fb={1:[]}
    for k in range(2,KM+1):
        x=[eta[i]*c[i]**(k-1) for i in range(n)]; y=mA(x); cand=[[y[i]-c[i]*x[i]/k for i in range(n)]]+[w for v in new for w in (mA(v),[c[i]*v[i] for i in range(n)])]
        new=[]
        for v in cand:
            p=E.add(v)
            if p is not None: new.append(E.r[p])
        piv[k]=set(p+1 for p in E.r); Fb[k]=list(E.r.values())
    d=[len(piv[k]) for k in range(4,KM+1)]
    print(' %s end: d_4..d_%d = %s   pivots accepted > 1e%d, rejected < 1e%d'%(name,KM,d,mp.log10(E.lo),mp.log10(E.hi)+1 if E.hi else -999))
    if len(piv[9])>14: return
    order=lambda i:max([k for k in range(1,KM+1) if i not in piv[k]])
    print('   stages 7..18, order (%d means >= %d): '%(KM,KM),' '.join('%d:%d'%(i,order(i)) for i in range(7,19)))
    print('   nodes: ',' '.join('%d:%s'%(i,mp.nstr(c[i-1],6)) for i in range(7,19)))
    act=lambda r,k:[mp.fdot((r[i],eta[i+1]*c[i+1]**j) for i in range(len(r))) for j in range(1,k+1)]
    R=lambda k,m:null([f[1:m] for f in Fb[k]],m-1)
    def KU(k,m):
        r=R(k,m); a=[act(x,k) for x in r]; rk=rank(a) if a else 0; return len(r)-rk,k-rk,(null(a,k) if a else null([],k))
    J=lambda f:[mpf(0)]+[x/(i+2) for i,x in enumerate(f)]; T=lambda f:[mpf(0)]+list(f)
    def Q(S,L):
        S=[list(f) for f in S]
        for _ in range(L): S=[f+[mpf(0)] for f in S]+[T(f) for f in S]+[J(f) for f in S]
        return rank(S) if S else 0
    print('   dim K_k(m): ','  '.join('K_%d(%d)=%d'%(k,m,KU(k,m)[0]) for k,m in ((4,8),(5,9),(5,10),(5,11),(5,12),(6,11),(6,12),(6,13),(6,14),(7,13),(7,15),(8,15))))
    print('   dim U_k(m): ','  '.join('U_%d(%d)=%d'%(k,m,KU(k,m)[1]) for k,m in ((5,9),(5,10),(5,11),(5,12),(6,12),(6,13),(6,14),(7,14))),
          '  dim Q_1(U_6(12)) =',Q(KU(6,12)[2],1),'  dim Q_2(U_5(10)) =',Q(KU(5,10)[2],2))
    ex=lambda k:max(piv[k]); print('   last pivots of F_7, F_8, F_9:',ex(7),ex(8),ex(9))
    for k in (6,7):
        b=[i for i in range(2,n+1) if i not in piv[k]][:6]; o=[order(i) for i in b]
        print('   Proposition 4, k = %d: b = %s, orders %s; K_%d(b3) = %d, K_%d(b5) = %d'%(k,b,o,k-1,KU(k-1,b[2])[0],k,KU(k,b[4])[0]),
              ' orders k,k,k+1,k+1: %s;  b5 and b6 both of order >= k+2: %s'%(o[:4]==[k,k,k+1,k+1],min(o[4:])>=k+2))
for fn in sys.argv[1:]:
    a={}; b={}
    for l in open(fn):
        t=l.split()
        if t and t[0]=='a': a[int(t[1])-1,int(t[2])-1]=mpf(t[3])
        elif t and t[0]=='b': b[int(t[1])-1]=mpf(t[2])
    n=max(b)+1; A=[[a.get((i,j),mpf(0)) for j in range(n)] for i in range(n)]; b=[b.get(i,mpf(0)) for i in range(n)]; c=[mp.fsum(r) for r in A]
    print(os.path.basename(fn),' max |bA-b(1-C)| =',mp.nstr(max(abs(mp.fsum(b[i]*A[i][j] for i in range(n))-b[j]*(1-c[j])) for j in range(n)),3))
    end('left',A,c,[mpf(1)]*n); end('right',[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[1-c[n-1-i] for i in range(n)],b[::-1]); sys.stdout.flush()
