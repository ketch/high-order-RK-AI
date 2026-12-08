"""Equality at every cut (NOTES, Theorem 2). dim U_j(s): polynomials of columns in E_j that vanish on stages 1..s; dim W_l(s): weights of rows in
hat-E_l that vanish after stage s. Computed from the definition. Exact modulo a prime (decimal tableaux are first checked numerically).
usage: cuts.py z12 | cuts.py FILE     (z12: the reduction of Zhang's 15-stage method stored in checks/dirk_lower)"""
import sys, json, os
from mpmath import mp, mpf
mp.dps=110
def load(a):
    if a=='z12':
        P,A,b,c=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../checks/dirk_lower/zhang12_modP.json'))); return P,A,b,6
    A={};b={}
    for l in open(a):
        q=l.split()
        if q and q[0]=='a': A[int(q[1])-1,int(q[2])-1]=mpf(q[3])
        if q and q[0]=='b': b[int(q[1])-1]=mpf(q[2])
    n=len(b); return None,[[A.get((i,j),mpf(0)) for j in range(n)] for i in range(n)],[b[i] for i in range(n)],7
P,A,b,q=load(sys.argv[1]); n=len(b); TOL=mpf(10)**-35; gap=[mpf(10)**9,mpf(0)]
norm=(lambda x:x%P) if P else (lambda x:x)
inv=(lambda x:pow(int(x),P-2,P)) if P else (lambda x:mpf(1)/x)      # mpf: 1/3 as a double would spoil every rank
def rank(M,cols=None):
    """rank; numerical case: complete pivoting after scaling the rows, gap recorded"""
    M=[r[:] for r in M if any(x!=0 for x in r)]; r=0
    if not M: return 0
    if not P: M=[[x/max(abs(y) for y in row) for x in row] for row in M]
    nc=len(M[0]); used=set()
    while r<len(M):
        if P:
            h=next(((i,k) for i in range(r,len(M)) for k in range(nc) if M[i][k]),None)
            if h is None: break
            i,k=h
        else:
            v,i,k=max((abs(M[i][k]),i,k) for i in range(r,len(M)) for k in range(nc))
            if v<TOL: gap[1]=max(gap[1],v); break
            gap[0]=min(gap[0],v)
        M[r],M[i]=M[i],M[r]; f=inv(M[r][k]); M[r]=[norm(x*f) for x in M[r]]
        for i in range(r+1,len(M)):
            g=M[i][k]
            if g!=0: M[i]=[norm(x-g*y) for x,y in zip(M[i],M[r])]
        r+=1
    return r
def E(A,c,z,K):
    """list of (polynomial, column, degree) spanning E_K, pruned by rank of the pairs"""
    L=K+1; out=[]; layer=[([norm(inv(1)) if i==0 else 0*z[0] for i in range(L)],z)]; basis=[]
    def add(v):
        for b_,k in basis:
            if v[k]!=0: g=v[k]; v=[norm(x-g*y) for x,y in zip(v,b_)]
        k=max(range(len(v)),key=lambda i:abs(v[i])) if not P else next((i for i,x in enumerate(v) if x),0)
        if (abs(v[k])<TOL if not P else v[k]==0): return False
        f=inv(v[k]); basis.append(([norm(x*f) for x in v],k)); return True
    for k in range(K+1):
        new=[]
        for p,x in layer:
            if add(p+x): out.append((p,x,k)); new.append((p,x))
        if k==K: break
        layer=[]
        for p,x in new:
            layer.append(([0*p[0]]+[norm(p[i]*inv(i+1)) for i in range(L-1)],[norm(sum(a*y for a,y in zip(r,x) if a!=0)) for r in A]))
            layer.append(([0*p[0]]+p[:-1],[norm(a*y) for a,y in zip(c,x)]))
    return out
def Udims(A,c,z,K):
    """dim U_j(s), j=K-1,K, s=0..n: rank of pairs - rank of the part on stages <= s - dim of F_j vanishing there"""
    e=E(A,c,z,K); D={}
    for j in (K-1,K):
        B=[(p,x) for p,x,k in e if k<=j]; dimE=rank([x for p,x in B]); npol=j+1; dimF=len(B)-npol; tot=len(B)
        # kernel of restriction to stages<=s among pairs: tot - rank(x[:s]); those with polynomial 0: tot - rank(p|x[:s])
        for s in range(n+1): D[j,s]=rank([p+x[:s] for p,x in B])-(rank([x[:s] for p,x in B]) if s else 0)
        D[j,'F']=dimF; D[j,'E']=dimE
    return D
c=[norm(sum(r)) for r in A]
L=Udims(A,c,[norm(inv(1))]*n,q)
Ar=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; R=Udims(Ar,[norm(1-x) for x in c[::-1]],b[::-1],q)
print('n',n,' dim F_%d,F_%d'%(q-1,q),L[q-1,'F'],L[q,'F'],' rows',R[q-1,'F'],R[q,'F'])
print('cut s        ',*['%2d'%s for s in range(1,n)])
for nm,a,bb in (('U_%d + W_%d'%(q,q-1),q,q-1),('U_%d + W_%d'%(q-1,q),q-1,q)):
    u=[L[a,s] for s in range(1,n)]; w=[R[bb,n-s] for s in range(1,n)]
    print('dim U_%d(s)   '%a,*['%2d'%x for x in u]); print('dim W_%d(s)   '%bb,*['%2d'%x for x in w]); print(nm,'  ',*['%2d'%(x+y) for x,y in zip(u,w)]); assert all(x+y==q for x,y in zip(u,w)),'equality fails'
if not P: print('smallest accepted / largest rejected pivot',mp.nstr(gap[0],3),mp.nstr(gap[1],3))
print('equality sum =',q,'holds at every cut')
