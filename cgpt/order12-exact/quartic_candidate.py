"""Optional research calculation. Fit the remaining scalar equation in w=h*h7
over Q(d), check held-out samples exactly, and factor the rational norm of the
fitted numerator. A fit on these samples does not establish a functional identity.
"""
from argparse import ArgumentParser
from math import lcm
import json

import flint
from evaluate import Circuit, HERE
from fields12 import Base, Extension, setup


def powers(x, degree):
    values = [Base.coerce(1)]
    for _ in range(degree):
        values.append(values[-1]*x)
    return values


def rational_fit(samples, degree):
    # Both degrees are at most degree, with a monic denominator.
    rows = []
    for w,value in samples:
        v = powers(w,degree)
        rows.append(v+[-value*x for x in v[:-1]]+[value*v[-1]])
    n = len(rows)
    assert n == 2*degree+1
    for j in range(n):
        k = next(i for i in range(j,n) if rows[i][j]!=0)
        rows[j],rows[k] = rows[k],rows[j]
        r = rows[j]
        r[j:] = [x/r[j] for x in r[j:]]
        for i in range(n):
            if i!=j:
                s = rows[i]
                s[j:] = [a-s[j]*b for a,b in zip(s[j:],r[j:])]
    sol = [r[-1] for r in rows]
    return sol[:degree+1],sol[degree+1:]+[Base.coerce(1)]


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--output', help='optional JSON file for the fitted numerator and norm')
    args=parser.parse_args()
    C=Circuit(HERE/'rk12_19_exact.txt')
    d,z=setup(C)
    rho=C.evaluator(['rho'],Base.coerce)({'d':d})[0]
    evaluate=C.evaluator(['r3','tail'],Extension.coerce)
    samples=[]
    for h in range(2,15):
        w=h*(d-h)/(1+rho*h)
        r,f=evaluate({'d':Extension(d),'z':z,'h':Extension(h)})
        assert r.b==0 and f.b==0
        samples.append((w,r.a,f.a))
    for col,degree in ((1,1),(2,4)):
        n=2*degree+1
        A,B=rational_fit([(row[0],row[col])for row in samples[:n]],degree)
        for row in samples:
            v=powers(row[0],degree)
            den=sum(c*x for c,x in zip(B,v))
            assert den!=0 and sum(c*x for c,x in zip(A,v))==row[col]*den
        print('degree',degree,'fit;',len(samples)-n,'held-out exact samples')
    A=[v/A[-1] for v in A]
    den=lcm(*(int(v.v.denom()) for v in A))
    ctx=flint.fmpz_mpoly_ctx.get(('d','w'))
    poly=ctx.from_dict({(i,j):int(q*den) for j,v in enumerate(A)
                        for i,q in enumerate(v.v.coeffs())})
    pd=ctx.from_dict({(i,0):v for i,v in enumerate(reversed(C.p))})
    res=poly.resultant(pd,0)
    norm=flint.fmpz_poly([])
    for (i,j),v in res.to_dict().items():
        assert i==0
        norm[j]=v
    norm=norm//norm.content()
    if norm.leading_coefficient()<0:
        norm=-norm
    assert norm.degree()==48 and norm.factor()[1]==[(norm,1)]
    print('norm of the fitted monic quartic: irreducible of degree 48')
    if args.output:
        with open(args.output,'x') as f:
            json.dump({'quartic_w_ascending_in_Qd':[[str(c)for c in v.v.coeffs()] for v in A],
                       'norm_w_ascending':[str(c) for c in norm.coeffs()]},f)


if __name__=='__main__':
    main()
