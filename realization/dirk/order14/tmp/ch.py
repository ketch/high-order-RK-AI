# chain of stages as moves on the spaces U(j) (subspaces of t P_{j-1}), modulo a prime
import random, sys
from sympy import Poly, symbols, GF, factor_list
P=2147483579
N=8
inv=lambda a: pow(a%P,P-2,P)
def rref(M):
    M=[r[:] for r in M]; piv=[]; r=0
    if not M: return M,piv
    for c in range(len(M[0])):
        k=next((i for i in range(r,len(M)) if M[i][c]%P),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r]; iv=inv(M[r][c]); M[r]=[a*iv%P for a in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]%P:
                f=M[i][c]; M[i]=[(a-f*b)%P for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    return M[:r],piv
def rank(M): return len(rref(M)[1])
def null(M,n):
    R,piv=rref(M); free=[c for c in range(n) if c not in piv]; out=[]
    for f in free:
        v=[0]*n; v[f]=1
        for r,c in zip(R,piv): v[c]=-r[f]%P
        out.append(v)
    return out
# polynomials: coefficient lists index i <-> t^(i+1), length N
def J(u): return [0]+[u[i]*inv(i+2)%P for i in range(N-1)]
def T(u): return [0]+u[:-1]
def comb(a,u,b,v): return [(a*x+b*y)%P for x,y in zip(u,v)]
def start():
    U={j:[[1 if k==i else 0 for k in range(N)] for i in range(j)] for j in range(0,N+1)}
    return U
def dims(U,m=7): return [len(U[j]) for j in range(1,m+1)]
def S(U,j,ka,x):
    return [comb(1,J(u),-ka,u) for u in U[j-1]]+[comb(1,T(u),-x,u) for u in U[j-1]]
def functional(U,j,ka,x,rnd=random):
    """random functional on tP_{j-1} vanishing on S, modulo functionals vanishing on U(j); None if none"""
    s=S(U,j,ka,x)
    ns=null(s,j if True else N) if s else [[1 if a==b else 0 for a in range(j)] for b in range(j)]
    ns=null([r[:j] for r in s],j) if s else ns
    kern=null([r[:j] for r in U[j]],j)
    if len(ns)<=len(kern): return None,0
    nu=[0]*N
    for v in ns:
        c=rnd.randrange(P)
        for i in range(j): nu[i]=(nu[i]+c*v[i])%P
    return nu,len(ns)-len(kern)
def apply(U,j,nu):
    V=dict(U)
    for i in range(1,j+1):
        vals=[sum(a*b for a,b in zip(nu,u))%P for u in U[i]]
        k=next((a for a,v in enumerate(vals) if v),None)
        if k is None: continue
        iv=inv(vals[k])
        V[i]=[comb(1,u,-vals[a]*iv%P,U[i][k]) for a,u in enumerate(U[i]) if a!=k]
    return V
def coords(U,j,s):
    """coordinates of vectors s in basis U[j]"""
    B=U[j]; R,piv=rref([[B[c][r] for c in range(len(B))]+[v[r] for v in s] for r in range(N)])
    assert piv==list(range(len(B))),(piv,len(B))
    return [[R[c][len(B)+k] for c in range(len(B))] for k in range(len(s))]
def interp(f,deg):
    xs=list(range(1,deg+2)); ys=[f(x) for x in xs]
    X=symbols('X'); 
    # Newton interpolation
    co=ys[:]; n=len(xs)
    for k in range(1,n):
        for i in range(n-1,k-1,-1): co[i]=(co[i]-co[i-1])*inv(xs[i]-xs[i-k])%P
    p=Poly(0,X,modulus=P)
    for k in range(n-1,-1,-1): p=p*Poly(X-xs[k],X,modulus=P)+Poly(co[k],X,modulus=P)
    return p
def det(M):
    M=[r[:] for r in M]; d=1; n=len(M)
    for c in range(n):
        k=next((i for i in range(c,n) if M[i][c]%P),None)
        if k is None: return 0
        if k!=c: M[c],M[k]=M[k],M[c]; d=-d
        d=d*M[c][c]%P; iv=inv(M[c][c])
        for i in range(c+1,n):
            f=M[i][c]*iv%P
            if f: M[i]=[(a-f*b)%P for a,b in zip(M[i],M[c])]
    return d%P
def detpoly(U,j,var,other,rel=0,rnd=random):
    """gcd of random compressions of S coordinates to square: roots = values where S != U(j).
    var='x' (other=ka) or 'ka' (other=x). rel: number of automatic relations"""
    from sympy import gcd
    d=len(U[j]); n=2*len(U[j-1]); g=None
    for rep in range(3):
        R=[[rnd.randrange(P) for _ in range(n)] for _ in range(d)]
        def f(z):
            ka,x=(other,z) if var=='x' else (z,other)
            s=coords(U,j,S(U,j,ka,x))
            return det([[sum(R[a][k]*s[k][c] for k in range(n))%P for c in range(d)] for a in range(d)])
        p=interp(f,n)
        g=p if g is None else g.gcd(p)
    return g
def roots(p):
    if p.is_zero: return 'ZERO'
    c,fl=p.factor_list(); out=[]
    for f,m in fl:
        out.append((int(-int(f.all_coeffs()[-1])*inv(int(f.all_coeffs()[0])))%P if f.degree()==1 else 'deg%d'%f.degree(),m))
    return out
