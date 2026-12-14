"""Read both modular quotient diagnostics. The factors here are proposals."""
import sympy as S
from height import reconstruct
import sys
k=S.Symbol("k")
p,q=1000003,1000033
def load(path,p):
    with open(path) as f:
        assert next(f).strip()=="finite 2352 infinity 356"
        t={}
        for line in f:
            _,e,_,d,poly=line.split()
            # Parse only nonnegative modular coefficients and powers.
            assert all(c in '0123456789+*^k' for c in poly)
            g=S.Poly(S.sympify(poly),k)
            assert g.degree()==int(d) and int(e) not in t
            t[int(e)]=[int(a)%p for a in g.all_coeffs()]
    assert sum(e*(len(v)-1) for e,v in t.items())==2352
    return t
a=load(sys.argv[1],p)
b=load(sys.argv[2],q)
assert a.keys()==b.keys()
for e in sorted(a):
    assert len(a[e])==len(b[e])
    val=[]
    for x,y in zip(a[e],b[e]):
        z=x+p*((y-x)*pow(p,-1,q)%q)
        t=reconstruct(z,p*q)
        if t is None:break
        val.append(S.Rational(*t))
    if len(val)==len(a[e]):
        print(e,S.factor(S.Poly.from_list(val,k).as_expr()))
    else:print(e,'unrecovered degree',len(a[e])-1)

