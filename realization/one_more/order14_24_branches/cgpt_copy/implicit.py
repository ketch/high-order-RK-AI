"""Relations homogeneous in the moments and isobaric in their indices.
A relation at the normalized node c=1 then holds for all c != 0.
"""
import itertools
import math
from collections import defaultdict
import sympy as S
from certificate import R, Q, moments, mons

x = S.Symbol('x')
def parametrization(state):
    if state=="IIa":
        a=x**3*(6*x**2-15*x+10)
        return [S.Poly(j*(x**(j-1)-a),x) for j in range(2,7)]
    # m_j = A_j B + D_j H for j >= 2 at c=1.
    a,d=[1],[0]
    for j in range(2,6):
        a.append(x*a[-1])
        d.append(x*d[-1]+j)
    cut=lambda r: 2*r[4]-6*r[3]+5*r[2]
    P,T=S.Poly(cut(a),x),S.Poly(cut(d),x)
    assert S.gcd(P,T).degree()==0
    return [S.Poly(a[j],x)*T-S.Poly(d[j],x)*P for j in range(5)]


def identities(state,degree):
    pars=parametrization(state)
    groups=defaultdict(list)
    for e in mons(degree):
        groups[sum(i*n for i,n in enumerate(e))].append(e)
    ans=[]
    for weight,exps in groups.items():
        if len(exps)==1:
            continue
        polys=[math.prod(p**n for p,n in zip(pars,e)) for e in exps]
        mat=S.Matrix([[p.nth(i) for p in polys] for i in range(1+max(p.degree() for p in polys))])
        for v in mat.nullspace():
            assert mat*v == S.zeros(mat.rows,1)
            L=math.lcm(*(int(a.q) for a in v))
            ans.append({e:int(a*L) for e,a in zip(exps,v) if a})
    return ans


def independent_relations(state,max_degree):
    # Keep new relations modulo products of those already found.
    piv={}
    def insert(z):
        z={e:Q(a) for e,a in z.items() if a}
        while z:
            k=max(z)
            if k not in piv:
                piv[k]={e:a/z[k] for e,a in z.items()}
                return True
            c=z[k]
            for e,a in piv[k].items():
                z[e]=z.get(e,0)-c*a
                if not z[e]:
                    del z[e]
        return False
    out=[]
    for d in range(2,max_degree+1):
        for g in out:
            for u in mons(d-sum(next(iter(g)))):
                insert({tuple(map(int.__add__,u,e)):a for e,a in g.items()})
        for z in identities(state,d):
            if insert(z): out.append(z)
        print(state,"degree",d,"relations kept",len(out),flush=True)
        if len(out)>=3: break
    return out


def substituted(state,degree):
    ms=moments()[2:]
    gs=independent_relations(state,degree)
    return [sum((a*math.prod(m**n for m,n in zip(ms,e)) for e,a in g.items()),R.zero) for g in gs]

if __name__=='__main__':
    import sys
    independent_relations(sys.argv[1],int(sys.argv[2]))
