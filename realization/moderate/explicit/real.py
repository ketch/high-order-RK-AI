"""High-precision (mpmath) linear algebra, seeds and stage-by-stage construction of systems from functionals (NOTES.md)."""
import sys; sys.dont_write_bytecode=True
import mpmath as mp, random
from mpmath import mpf
mp.mp.dps=70
TOL=lambda: mpf(10)**(-mp.mp.dps//2)
def dot(a,b): return mp.fdot(a,b)
def rref(M,nc=None,tol=None):
    """reduced row echelon form with partial pivoting over the first nc columns; returns rows, pivots"""
    M=[list(r) for r in M]; tol=tol or TOL(); m=len(M[0]) if M else 0; nc=m if nc is None else nc; r=0; pv=[]
    for j in range(nc):
        if r==len(M): break
        k=max(range(r,len(M)),key=lambda i:abs(M[i][j]))
        if abs(M[k][j])<tol: continue
        M[r],M[k]=M[k],M[r]; v=1/M[r][j]; M[r]=[x*v if x else x for x in M[r]]; R=M[r]; nzc=[c for c in range(m) if R[c]]
        for i in range(len(M)):
            if i!=r and M[i][j]:
                a=M[i][j]; Mi=M[i]
                for c in nzc: Mi[c]-=a*R[c]
        pv.append(j); r+=1
    return M,pv
def solve(M,b,tol=None,rnd=None):
    """solution x of M x = b (M: list of rows); free variables 0 or random. Asserts consistency."""
    n=len(M[0]); R,pv=rref([list(r)+[v] for r,v in zip(M,b)],n,tol); tol=tol or TOL()
    for i in range(len(pv),len(R)):
        if abs(R[i][n])>tol*10**6: raise ValueError("inconsistent %s"%mp.nstr(R[i][n],3))
    free=[j for j in range(n) if j not in pv]; x=[mpf(0)]*n
    for j in free: x[j]=mpf(rnd.randint(-99,99))/50 if rnd else mpf(0)
    for i,j in enumerate(pv): x[j]=R[i][n]-sum((R[i][f]*x[f] for f in free),mpf(0))
    return x,free
def null(M,n,tol=None):
    R,pv=rref(M,None,tol) if M else ([],[]); out=[]
    for j in range(n):
        if j in pv: continue
        v=[mpf(0)]*n; v[j]=mpf(1)
        for i,p in enumerate(pv): v[p]=-R[i][j]
        out.append(v)
    return out
# polynomials: coefficient lists, increasing degree. functionals: value lists on 1,t,t^2,...
def J(u): return [mpf(0)]+[a/(i+1) for i,a in enumerate(u)]
def tx(u,x): return [(u[i-1] if i else 0)-(x*u[i] if i<len(u) else 0) for i in range(len(u)+1)]
def app(f,u): return mp.fsum(a*b for a,b in zip(f,u)) if len(u)<=len(f) else _err()
def _err(): raise IndexError("functional too short")
def E_(x,n): return [mpf(x)**d for d in range(n)]
def I_(x,n): return [mpf(x)**(d+1)/(d+1) for d in range(n)]
def fJ(f): return [f[d+1]/(d+1) for d in range(len(f)-1)]          # f(J .)
def ft(f,x): return [f[d+1]-x*f[d] for d in range(len(f)-1)]        # f((t-x).)
def lin(*cs): n=min(len(f) for _,f in cs); return [mp.fsum(c*f[d] for c,f in cs) for d in range(n)]
class Sys:
    """(A,C,z) with rows of known order and functional. nonlinear=True: z=1 and rows are good rows (the caller is responsible for the valuations)"""
    def __init__(s,A,b,q,nonlinear):
        """start: a method (A,b) of order q, followed by the evaluation at 1"""
        n=len(b); s.A=[list(map(mpf,r))+[mpf(0)]*(n-len(r)) for r in A]+[list(map(mpf,b))]; s.n=n+1
        for r in s.A: r+= [mpf(0)]*(s.n-len(r))
        s.c=[mp.fsum(r) for r in s.A]; s.z=[mpf(1)]*s.n; s.nl=nonlinear; s.rows=[]; L=24
        e=lambda i:[mpf(1) if k==i else mpf(0) for k in range(s.n)]
        s.rows.append((99,E_(0,L),e(0))); s.rows.append((q,E_(1,q+1),e(n)))
        for i in range(q): s.rows.append((q-1-i,[mpf(1)/(d+i+1) for d in range(q-i)],[mpf(w)*s.c[k]**i for k,w in enumerate(b)]+[mpf(0)]))
    def avail(s,j): return [(f[:j+1],r) for o,f,r in s.rows if o>=j]
    def row(s,j,f,zero=(),rnd=None):
        """row of order j with functional f[:j+1], vanishing at the stages in zero"""
        T=s.avail(j); M=[[t[0][d] for t in T] for d in range(j+1)]+[[t[1][k] if k<len(t[1]) else mpf(0) for t in T] for k in zero]
        y,fr=solve(M,list(f[:j+1])+[mpf(0)]*len(zero),None,rnd); r=[mpf(0)]*s.n
        for a,t in zip(y,T):
            if a:
                for k,v in enumerate(t[1]): r[k]+=a*v
        return r
    def stage(s,x,o,nu,rnd=None,mp_row=None):
        """adds a stage of order o with node x and functional nu; returns its row"""
        x=mpf(x); same=[k for k in range(s.n) if abs(s.c[k]-x*1)<TOL()]
        g=s.row(o-1,fJ(nu[:o+1]),(),rnd if rnd else None); f=[-v for v in ft(nu[:o+1],x)]
        if max(abs(v) for v in f)<TOL(): m=[mpf(0)]*s.n
        else:
            mr=mp_row if mp_row is not None else s.row(o-1,f,same,rnd); mr=mr+[mpf(0)]*(s.n-len(mr)); assert all(abs(mr[k])<TOL() for k in same),"node used"
            m=[mr[k]/(s.c[k]-x) if k not in same else mpf(0) for k in range(s.n)]
        z=nu[0]+mp.fsum(m[k]*s.z[k] for k in range(s.n)); row=[g[j]+mp.fsum(m[k]*s.A[k][j] for k in range(s.n) if m[k]) for j in range(s.n)]
        if s.nl: assert abs(z)>TOL(),"z=0"; row=[v/z for v in row]; zs=mpf(1); coef=z
        else: zs=z; coef=mpf(1)
        assert abs(mp.fsum(row[j]*s.z[j] for j in range(s.n))-x*zs)<TOL()*max(1,max(abs(v) for v in row)),"row sum"
        for r in s.A: r.append(mpf(0))
        s.A.append(row+[mpf(0)]); s.c.append(x); s.z.append(zs); r=[-v for v in m]+[coef]; s.n+=1; s.rows.append((o,list(nu[:o+1]),r)); return r
    def U(s,j): return null([f for f,_ in s.avail(j)],j+1)
def cv8():
    """Cooper and Verner's 11-stage method of order 8 (written down from memory, checked by order conditions in the scripts)"""
    s=mp.sqrt(21); q=mpf
    A=[[],[q(1)/2],[q(1)/4,q(1)/4],[q(1)/7,(-7-3*s)/98,(21+5*s)/49],[(11+s)/84,0,(18+4*s)/63,(21-s)/252],[(5+s)/48,0,(9+s)/36,(-231+14*s)/360,(63-7*s)/80],
       [(10-s)/42,0,(-432+92*s)/315,(633-145*s)/90,(-504+115*s)/70,(63-13*s)/35],[q(1)/14,0,0,0,(14-3*s)/126,(13-3*s)/63,q(1)/9],
       [q(1)/32,0,0,0,(91-21*s)/576,q(11)/72,(-385-75*s)/1152,(63+13*s)/128],[q(1)/14,0,0,0,q(1)/9,(-733-147*s)/2205,(515+111*s)/504,(-51-11*s)/56,(132+28*s)/245],
       [0,0,0,0,(-42+7*s)/18,(-18+28*s)/45,(-273-53*s)/72,(301+53*s)/72,(28-28*s)/45,(49-7*s)/18]]
    return [list(map(mpf,r)) for r in A],[q(1)/20]+[q(0)]*6+[q(49)/180,q(16)/45,q(49)/180,q(1)/20]
# ---- rooted trees ------------------------------------------------------------------------------------------------
from functools import lru_cache
@lru_cache(None)
def trees(n):
    def forests(m,mx):
        if m==0: yield (); return
        for k in range(min(m,mx[0]),0,-1):
            for i in range(len(trees(k))):
                if (k,i)<=mx:
                    for f in forests(m-k,(k,i)): yield ((k,i),)+f
    return tuple(forests(n-1,(n-1,10**9)))
def stage_errors(A,N):
    """valuation v_s of U_s - y(c_s) for each stage, up to N: all trees"""
    n=len(A); c=[mp.fsum(r) for r in A]; U={}; g={}; v=[N+1]*n
    for k in range(1,N+1):
        U[k]=[]; g[k]=[]
        for t in trees(k):
            X=[mpf(1)]*n; ga=mpf(k)
            for (a,i) in t: X=[x*y for x,y in zip(X,U[a][i])]; ga*=g[a][i]
            u=[mp.fsum(r[j]*X[j] for j in range(len(r)) if r[j]) for r in A]; U[k].append(u); g[k].append(ga)
            for s in range(n):
                if v[s]>k and abs(u[s]-c[s]**k/ga)>TOL(): v[s]=k
    return v
def order(A,b,N):
    n=len(b); U={}; g={}
    for k in range(1,N+1):
        U[k]=[]; g[k]=[]; worst=mpf(0)
        for t in trees(k):
            X=[mpf(1)]*n; ga=mpf(k)
            for (a,i) in t: X=[x*y for x,y in zip(X,U[a][i])]; ga*=g[a][i]
            worst=max(worst,abs(mp.fdot(b,X)*ga-1)); U[k].append([mp.fsum(r[j]*X[j] for j in range(len(r)) if r[j]) for r in A] if k<N else None); g[k].append(ga)
        if worst>TOL(): return k-1,worst
    return N,worst
if __name__=='__main__':
    A,b=cv8(); print("Cooper-Verner order",order(A,b,9)); print("stage errors v_s",stage_errors(A,6))
