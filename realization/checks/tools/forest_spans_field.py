"""Own test of an exact tableau over Q(theta) modulo a prime p with a root of the defining polynomial.
For each number k of vertices: span of the pairs (stage vector of a forest with k vertices, kappa), kappa = product of 1/gamma. Condition of order k+1: b.v = kappa/(k+1)."""
import sys,json,gzip,random
from fractions import Fraction
import numpy as np
from sympy import Poly,symbols,nextprime,factor_list,GF
f,top=sys.argv[1],int(sys.argv[2]); x=symbols('x'); pol=Poly([441,0,-5880,0,25816,0,-42784,0,21904],x)
D=json.loads(gzip.decompress(open(f,'rb').read())); random.seed(int(sys.argv[3])); done=0
while done<2:
    p=nextprime(random.randrange(2**30,2**31-10**6)); fl=factor_list(pol.as_expr(),modulus=p)[1]; r=[(-int(Poly(g,x).all_coeffs()[1])*pow(int(Poly(g,x).all_coeffs()[0]),-1,p))%p for g,m in fl if Poly(g,x).degree()==1]
    if not r: continue
    th=r[0]; assert int(pol.eval(th))%p==0; n=int(sys.argv[4]); A=np.zeros((n,n),dtype=np.int64); b=np.zeros(n,dtype=np.int64)
    for k,c in D.items():
        v=0
        for t in reversed(c): t=Fraction(t); v=(v*th+t.numerator*pow(t.denominator,-1,p))%p
        w=k.split()
        if w[0]=='a': i,j=int(w[1]),int(w[2]); assert 1<=j<i<=n; A[i-1,j-1]=v
        else: b[int(w[1])-1]=v
    dot=lambda M,v: (np.array([sum(int(s) for s in (M[i]*v%p)) for i in range(M.shape[0])],dtype=object)%p).astype(np.int64)
    class Span:
        def __init__(s): s.rows=[];s.piv=[]
        def add(s,v):
            v=v.copy()
            for q,u in zip(s.piv,s.rows):
                if v[q]: v=(v-v[q]*u)%p
            nz=np.nonzero(v)[0]
            if len(nz)==0: return
            s.rows.append(v*pow(int(v[nz[0]]),-1,p)%p); s.piv.append(nz[0])
    one=Span(); one.add(np.ones(n+1,dtype=np.int64)); F=[one]; T=[None]; first=None; dims=[]
    for k in range(top+1):
        if any((int(dot(b[None,:],v[:n])[0])*(k+1)-int(v[n]))%p for v in F[k].rows): first=k+1; break
        T.append([np.append(dot(A,v[:n]),int(v[n])*pow(k+1,-1,p)%p) for v in F[k].rows])        # trees with k+1 vertices
        S=Span()
        for i in range(1,k+2):
            for t in T[i]:
                for u in F[k+1-i].rows: S.add(t*u%p)
        F.append(S); dims.append(len(S.rows))
    print('prime',p,'root',th,'first failing order',first,'dimensions',dims); done+=1
