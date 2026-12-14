"""Horizontal branches meeting the four nonreduced monomial sections of A2."""
from fractions import Fraction
from itertools import permutations
import sys
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from a2_sections import base
from a2_quartic_sections import gram
from central_matrix import global_forms


def run(j):
    w=sp.Symbol('w')
    K=sp.QQ.frac_field(w)
    g0=([1,-16,72,-120,66],[1,-18,90,-165,99],
        [1,-20,110,-220,143],[1,-22,132,-286,Fraction(1001,5)])[j-2]
    f=[K.convert(int(i==j)) for i in range(1,6)]
    g=list(map(K.convert,g0));F=[[[K.convert(z) for z in r] for r in M] for M in global_forms(w)]
    fi=[i for i in range(5) if i!=j-1];gi=range(1,5)
    def val(M,x,y):
        return sum((a*b*c for a,r in zip(y,M) for b,c in zip(x,r) if a and b and c),K.zero)
    J=DomainMatrix([[sum(g[k]*M[k][i] for k in range(5)) for i in fi]+
                    [sum(a*b for a,b in zip(f,M[k])) for k in gi] for M in F],(8,8),K)
    _,cols=J.rref();_,rows=J.transpose().rref()
    assert len(cols)==len(rows)==7
    free,=set(range(8))-set(cols);last,=set(range(8))-set(rows)
    pivot=J.extract(rows,cols);inv=pivot.inv();jac=J.to_list()
    fs=[f];gs=[g]
    limit=2*j-3
    for k in range(1,max(j,limit)+1):
        freeval=K.one if k==1 else K.zero
        rhs=[-sum((val(M,fs[i],gs[k-i]) for i in range(1,k)),K.zero)
             -jac[r][free]*freeval for r,M in enumerate(F)]
        v=inv*DomainMatrix([[rhs[r]] for r in rows],(7,1),K)
        v8=[K.zero]*8;v8[free]=freeval
        for c,(entry,) in zip(cols,v.to_list()):v8[c]=entry
        residual=sum((jac[last][i]*v8[i] for i in cols),K.zero)-rhs[last]
        if k<j:assert not residual
        if k==j:leading=residual
        ff=[K.zero]*5;gg=ff.copy()
        for i,z in zip(fi,v8[:4]):ff[i]=z
        for i,z in zip(gi,v8[4:]):gg[i]=z
        fs.append(ff);gs.append(gg)
    H=(91*w*w-98*w+15,7*w-6,9*w-7,2*w-1)[j-2]
    L=sp.Poly(H,w,domain=sp.QQ)
    def order(expr):
        z=sp.Poly(expr,w,domain=sp.QQ);d=0
        assert z
        while z.rem(L).is_zero:z=z.exquo(L);d+=1
        return d
    def ord_field(q):
        n,d=sp.fraction(K.to_sympy(q));return order(n)-order(d)
    assert L.is_irreducible and L.eval(0) and L.eval(1)
    assert ord_field(pivot.det())==0 and ord_field(leading)==1
    # The implicit seven-row surface has coordinates (x,w). The true
    # moving branch has w-w0=O(x). Certify the order of its Gram determinant
    # by total local degree; all coefficients above the truncation order are integral.
    # Work modulo x^(limit+1) over Q(w); denominators are pivot units at L.
    from a2_round3 import moment_matrix
    vals=[]
    for k in range(limit+1):
        vals.append([sum(v*K.convert(gram(i,h+1)-(1-w)*gram(i,h)) for h,v in enumerate(gs[k],1))
                     *Fraction(1,(i-1)*i) for i in range(3,8)])
    class Jet:
        def __init__(self,c):self.c=c
        def __add__(self,z):
            if z==0:return self
            return Jet([a+b for a,b in zip(self.c,z.c)])
        __radd__=__add__
        def __neg__(self):return Jet([-z for z in self.c])
        def __sub__(self,z):return self+-z
        def __mul__(self,z):
            if z==0:return Jet([K.zero]*(limit+1))
            return Jet([sum((a*b for a,b in zip(self.c[:d+1],z.c[d::-1]) if a and b),K.zero)
                        for d in range(limit+1)])
        __rmul__=__mul__
    M=moment_matrix([Jet(list(z)) for z in zip(*fs)],[Jet(list(z)) for z in zip(*vals)])
    D=Jet([K.zero]*(limit+1))
    for p in permutations(range(4)):
        u=M[0][p[0]]
        for i in range(1,4):u=u*M[i][p[i]]
        D=D-u if sum(a>b for i,a in enumerate(p) for b in p[i+1:])%2 else D+u
    charge=min([limit+1]+[k+ord_field(q) for k,q in enumerate(D.c) if q])
    print('[X] monomial',j,'simple residual branch at',H,'degree',L.degree(),
          'Gram order at least',charge,'charge',charge*L.degree(),flush=True)
    assert charge==(2,4,6,8)[j-2]
    return charge*L.degree()


if __name__=='__main__':run(int(sys.argv[1]))
