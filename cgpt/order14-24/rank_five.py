"""Rank-deficient A quintic with K in its second word span."""
import itertools
import sympy as S
from fractions import Fraction as F

K=(0,1,-27,225,-825,1485,-1287,429)
r,x=S.symbols('r x')
def normal():
    f=[0,1]
    for i in range(1,5):
        f.append(S.expand(f[i]*F(5-i,2*i*(i+1))*(1+(i-1)*r)))
    return f

def columns(f):
    T=lambda v:[0]+v
    J=lambda v:[0]+[a*F(1,i+1) for i,a in enumerate(v)]
    return [f,J(f),T(T(f)),T(J(f)),J(J(f))]

def minors():
    cols=columns(normal())+[[0]+[K[i]*x**(i-1) for i in range(1,8)]]
    A=S.Matrix([[v[i] if i<len(v) else 0 for v in cols] for i in range(1,8)])
    out=[]
    for i in (5,6):
        d=A[[0,1,2,3,4,i],:].to_DM().det().as_expr()
        out.append(S.Poly(d,x,r,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr())
    return out

def verify():
    import double_node as D
    from endpoint_pair import tests
    a,b=minors()
    resultant=S.factor_list(S.resultant(a,b,x))[1]
    print('[X] K in rank-five span, shape resultant',resultant)
    got=[]
    for h,_ in resultant:
        R,=S.solve(h,r)
        if R in [-1,F(-1,2),F(-1,3)]:continue
        common=S.Poly(S.gcd(a.subs(r,R),b.subs(r,R)),x).monic()
        for root in S.polys.polytools.all_roots(common):
            if not root:continue
            got.append((R,root))
    assert set(got)=={(S.Rational(1,d),S.Rational(-1,2*d)) for d in range(7,12)}
    # Binomial f=t+v t^5. First five columns here are independent at v!=0.
    v=S.Symbol('v'); f=[0,1,0,0,0,v]
    cols=columns(f); cols=[cols[i] for i in (0,1,2,3)]+[[0]+f,list(K)]
    A=S.Matrix([[col[i] if i<len(col) else 0 for col in cols] for i in range(1,8)])
    g=S.Poly(S.gcd_list([A[list(ix),:].det() for ix in itertools.combinations(range(7),6)]),v).monic()
    assert g.as_expr()==v**2
    print('[X] binomial augmented-minor gcd',g.as_expr())
    for d in range(7,12):
        f=[(S.sympify(z).subs(r,S.Rational(1,d))*(-2*d)**(i-1) if i else 0)
           for i,z in enumerate(normal())]
        variables=S.symbols('g1:6')
        M=S.linear_eq_to_matrix(tests(f,[0,*variables]),variables)[0]
        supports=[tuple(j+1 for j,a in enumerate(row) if a) for row in M.nullspace()]
        expected=list(range(max(1,d-7),d-5))
        assert supports==[(j,) for j in expected]
        rows=D.conditions([D.P(q) for q in f],D.z); j=d-7
        assert all(not row[j] for row in rows)
        g=D.zero
        for I in itertools.combinations(range(8),4):
            g=D.gcd_add(g,D.det([[u for i,u in enumerate(rows[n]) if i!=j] for n in I]))
            if g==D.one:break
        assert g
        while not sum(g.values()):g=g.exquo(D.z-1)
        assert g.monic()==D.one
        print('[X] rank-five shape',d,'f',f[1:],'A1 allowed exponents',expected,
              'A2 kernel for w != 1 is monomial of degree',j+1)
        # Removing the nonmonomial requirement leaves a zero over Q for both tests.
        assert M[:,j]==S.zeros(6,1)
if __name__=='__main__':verify()
