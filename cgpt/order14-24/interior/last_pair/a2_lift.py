"""Verify distinct characteristic-zero A2 common-quartic exclusions in a reduced residue algebra."""
from pathlib import Path
import ast
import json
import sys
from math import factorial
from fractions import Fraction

import algebra_mod as ar
from regular_fibre import necessity

def poly(words):
    return ar.read(' '.join(map(str,words)))

def point_data(path):
    dim, payload = ast.literal_eval(Path(path).read_text().rstrip().rstrip(':'))
    p,n,d,labels,form,out = payload
    assert (dim,n)==(0,10)
    assert labels==['q2','q3','q4','g2','g3','g4','g5','w','G','u']
    assert form==[0]*9+[1]
    _, (H,den,params)=out
    assert len(H[1])==d+1 and H[0]==d
    return p,H[1],den[1],params

def transpose(L):
    return [list(v) for v in zip(*L)]

def rank(rows):
    R=[list(v) for v in rows]
    i=0
    for j in range(len(R[0])):
        r=next((r for r in range(i,len(R)) if R[r][j]),None)
        if r is None:continue
        R[i],R[r]=R[r],R[i]
        inv=ar.elt(R[i][j]).inv()
        R[i]=[x*inv for x in R[i]]
        for r in range(i+1,len(R)):
            if R[r][j]:R[r]=[u-R[r][j]*v for u,v in zip(R[r],R[i])]
        i+=1
        if i==len(R):break
    return i

def j(f):
    return [0]+[v*Fraction(1,i+2) for i,v in enumerate(f)]

def pair(f,g):
    return sum(v*u*Fraction(factorial(i)*factorial(j),factorial(i+j+1))
               for i,v in enumerate(f,1) for j,u in enumerate(g,1))

def lin(f,x):
    return [a-x*b for a,b in zip([0]+f,f+[0])]

def powers(x,n):
    return [x**i for i in range(n)]

def main(path):
    p,H,den,coords=point_data(path)
    ar.init(p)
    mod=poly(H)
    derivative=poly([j*v for j,v in enumerate(H) if j])
    repeated=ar.E(ar.op(b'g',mod.p,derivative.p))
    mod=ar.E(ar.op(b'/',mod.p,repeated.p))
    print('[M] projected degree, squarefree degree',len(H)-1,ar.deg(mod.p),flush=True)
    spec=json.loads(Path(__file__).with_name('quartic-tensors.json').read_text())['one_quartic']
    def check():
        den0=ar.reduced(poly(den))
        values=[-ar.reduced(poly(v))/den0 for ((_,v),) in coords]
        u=ar.reduced(poly([0,1]))
        # The sign and normalization of the parametrization are checked by substitution.
        def residual(z):
            q,g=[1]+z[:3],[1]+z[3:7]
            w,G=z[7:]
            m=[w**i*G**j for i,j in spec['monomial_exponents']]
            return [sum(c*q[i]*g[j]*a for j,row in enumerate(T) for i,co in enumerate(row)
                        for c,a in zip(co,m) if c) for T in spec['integer_bilinear_forms']]
        assert not any(residual(values))
        q,g=[1]+values[:3],[1]+values[3:7]
        w,G=values[7:]
        assert not (u*q[-1]*g[-1]*w*(1-w)*G-1)
        assert (q[-1]*g[-1]*w*(1-w)*G).inv()
        f=lin(q,G)
        B0=pair(j(f),g)
        if not B0:return 'zero coupling'
        assert B0.inv()
        def normal_rank(z):
            tz=[0]+z; J=j(z)
            return rank([v+[0]*(7-len(v)) for v in (z,tz,[0]+tz,J,[0]+J,j(J))])
        if min(normal_rank(f),normal_rank(g))!=6:return 'rank deficient'
        D=[]
        for k in range(9):
            shifted=list(values);shifted[k]+=1
            D.append(residual(shifted))
        if rank(D)!=9:return 'singular'
        # Distinct residue roots must give distinct central pairs. The first
        # common-quartic node is unique by the linear univariate gcd below.
        seq=[pair([0]*i+[1],lin(g,1-w)) for i in range(7)]
        tail=[sum(f[i]*seq[j+2]*Fraction(1,(j+2)*(j+3))
                  for j in range(4) for i in range(j+1,5) if i-j-1==k)
              for k in range(4)]
        common=ar.gcd(f,tail)
        assert len(common)>=2 and not sum(c*G**i for i,c in enumerate(common))
        if len(common)!=2:return 'nonunique quartic node'
        opp=[pair(lin(f,w),[0]*i+[1]) for i in range(7)]
        from a2_round3 import moment_matrix, weights
        from itertools import permutations
        ell=weights(opp)
        assert not sum(a*b for a,b in zip(g,ell))
        mat=moment_matrix(g,ell)
        det=ar.elt(0)
        for perm in permutations(range(4)):
            term=ar.elt((-1)**sum(a>b for j,a in enumerate(perm) for b in perm[j+1:]))
            for i,col in enumerate(perm):term*=mat[i][col]
            det+=term
        assert det.inv()
        F,P=necessity(opp)
        if len(F)!=8 or len(P)!=13:return 'opposite degree drop'
        assert ar.elt(F[-1]).inv() and ar.elt(P[-1]).inv()
        if len(ar.gcd(F,P))!=1:return 'opposite prefix unresolved'
        return 'certified'
    parts=ar.all_fibres(mod,check)
    print('[X] simple common-quartic lifts, opposite prefix test at',p,parts,flush=True)
    count=sum(d for d,kind in parts if kind=='certified')
    assert count==554
    print('[X] distinct excluded central pairs; reflected four-by-four determinant is a unit at all lifts',count,flush=True)

if __name__=='__main__':
    main(sys.argv[1])
