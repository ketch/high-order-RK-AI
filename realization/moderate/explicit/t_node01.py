"""Exact check for NOTES.md, Section 5: a stage S of order j=e-2 at the node 0 or 1 of the seed is not admissible.
f in P_{j-1}: f(x)=1 at x in {0,1}, f=0 at the other end, mu t^i f = 0 for i <= q0-j. If Jq, (t-x)q, (t-x)f are independent in the 3-dimensional U(j),
then S is nonzero on (t-x)f, so the row m' has a nonzero entry at the seed's own stage at x."""
import sympy as sp
t=sp.symbols('t')
for e,q0 in ((7,6),(8,8),(9,10)):
    j=e-2; R=sp.Rational; mu=lambda i,n:[R(1,k+i+1) for k in range(n)]
    A=lambda m:[[1]+[0]*m,[1]*(m+1)]+[mu(i,m+1) for i in range(q0-m)]           # A(m)
    q=sp.Matrix(A(j-1)).nullspace(); assert len(q)==1; q=list(q[0]); assert len(sp.Matrix(A(j)).nullspace())==3
    Jq=[0]+[a/(k+1) for k,a in enumerate(q)]
    for x in (0,1):
        M=sp.Matrix(A(j-1)); rhs=sp.zeros(M.rows,1); rhs[0 if x==0 else 1]=1; s=sp.symbols('s0:%d'%j); f=list(list(sp.linsolve((M,rhs),*s))[0]); f=[sp.sympify(a).subs({v:0 for v in s}) for a in f]
        T=lambda u:[(u[k-1] if k else 0)-(x*u[k] if k<len(u) else 0) for k in range(len(u)+1)]
        V=sp.Matrix([Jq,T(q),T(f)]); assert all(v==0 for v in sp.Matrix(A(j))*V.T); print("e",e,"node",x,"rank of Jq,(t-x)q,(t-x)f:",V.rank()); assert V.rank()==3
