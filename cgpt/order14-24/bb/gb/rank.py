"""Check the elimination in the Gb opening before choosing a place."""
from itertools import combinations
import sympy as S

def check(k, q, J, mul, d, P, sn):
    s, p, h = S.symbols("s p h")
    m = [p, -s, 1]
    b = mul(q,m)
    g = J(J(q))
    core = [g, [0]+g, J(g), mul(m,J(q))]
    def minors(last):
        M = S.Matrix([(row + [0]*7)[1:7] for row in core+[last]])
        return [S.Poly(M[:,idx].det(method="domain-ge"),s,p,k).clear_denoms(convert=True)[1].as_expr()
                for idx in combinations(range(6),5)]
    base = minors([0]+b)
    extra = minors(b)+minors(J(b))
    G = S.groebner([r.subs(p,0) for r in base+extra] + [h*k*(k-1)*(18*k**3-39*k**2+25*k-3)-1],h,s,k,domain=S.QQ)
    assert G.contains(S.Integer(1))
    H = S.groebner(base+[h*p*k*(k-1)*(18*k**3-39*k**2+25*k-3)-1],h,s,p,k,domain=S.QQ)
    assert H.contains(S.expand(d*p-P)) and H.contains(S.expand(d*s-sn))
    assert S.gcd(d,P)==1
    print("zero product excluded, both rational expressions verified")
