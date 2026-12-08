"""Test moment pencils in factorial coordinates, including the extra degree ten."""
import sys
import sympy as s
from itertools import combinations
from math import factorial
t=s.symbols("t")
A,B,H=s.symbols("A B H")
def powers(W):
    return W+[s.Poly(t*p,t) for p in W]+[p.integrate() for p in W]
def test(a,n):
    # Solve the two first-order differential equations simultaneously by coefficient matching.
    u,v=s.symbols('u0:'+str(n+1)),s.symbols('v0:'+str(n+1))
    eq=[(i-a)*u[i]+v[i] for i in range(n+1)]
    eq+=[i*v[i]-(i+1)*(v[i+1] if i<n else 0)+n*(n-a)*u[i] for i in range(n+1)]
    z,=s.linear_eq_to_matrix(eq,u+v)[0].nullspace()
    U=[s.Poly(sum(i*z[o+i]*t**(i-1) for i in range(1,n+1)),t) for o in [0,n+1]]
    co=lambda W:s.Matrix([[p.nth(i)*factorial(i) for i in range(1,13)] for p in W])
    if co(powers(U)).rank()!=4:return "nonregular"
    # Remove redundant polynomial rows before the next growth.
    W=U[:]
    for _ in range(3):
        W=powers(W); W=[W[i] for i in co(W).T.rref()[1]]
    Z=co(W).nullspace()
    # Choose a complementary set of columns for the seven-by-seven determinant.
    omit=co(U).rref()[1];cols=[j for j in range(1,10) if j-1 not in omit]
    for i in range(len(Z)):
        pars=s.symbols('z:'+str(len(Z)-i-1))
        vals=Z[i]+sum((c*v for c,v in zip(pars,Z[i+1:])),s.zeros(12,1))
        m=[0]+list(vals)
        eq=[((j+1)*(j+2)-H)*m[j+2]-(j+1)*A*m[j+1]+B*m[j] for j in range(1,11)]
        # In these coordinates the determinant is independent of the individual nodes.
        G=s.groebner(eq,A,B,H,*pars,order="grevlex",domain=s.QQ)
        if G.contains(s.Integer(1)):continue
        red=lambda p:G.reduce(s.expand(p))[1]
        rows=[[m[j],m[j+1],(j+1)*m[j+1],m[j+2],(j+2)*m[j+2],m[j+3],(j+3)*m[j+3]] for j in cols]
        # Exterior product, reduced after each row.
        minors={():s.Integer(1)}
        for row in rows:
            nxt={}
            for subset,v in minors.items():
                for k,h in enumerate(row):
                    if k in subset:continue
                    key=tuple(sorted(subset+(k,)))
                    nxt[key]=nxt.get(key,0)+(-1)**sum(z>k for z in subset)*v*h
            minors={c:v for c,z in nxt.items() if (v:=red(z))!=0}
        if not minors:continue
        det=next(iter(minors.values()));aux=s.Dummy()
        test=s.groebner(list(G)+[aux*H*(A*A-4*B)*det-1],aux,A,B,H,*pars,order="grevlex",domain=s.QQ)
        if not test.contains(s.Integer(1)):return "SURVIVES, chart %s"%i
    return "excluded"
if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        for a in range(2,n):print(n,a,test(a,n),flush=True)
