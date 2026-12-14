"""Univariate gcds over Q[a]/L. FLINT first reduces each input modulo L."""
import sympy as S
from algebra import pol
from functools import reduce
from sympy.polys.rings import ring
A,B=S.symbols('a b')
class Fibre:
    def __init__(self,L):
        self.L=L
        self.mod=S.Poly(str(L).replace('^','**'),A,domain=S.QQ)
        self.field=S.QQ.alg_field_from_poly(self.mod)
        self.ring,self.b=ring('b',self.field)
    def get(self,f):
        v=pol(f).rem(self.L)
        if not v:return self.ring.zero
        p=S.Poly(str(v).replace('^','**'),A,B,domain=S.QQ)
        terms={}
        for (i,j),c in p.terms():
            a=terms.setdefault(j,[S.QQ.zero]*self.mod.degree());a[i]=S.QQ.convert(c)
        return self.ring.from_dict({(j,):self.field.new(a[::-1]) for j,a in terms.items()})
    def unpack(self,f):
        out=pol(0)
        for (j,),co in f.items():
            v=pol(0)
            for x in co.to_list():v=v*pol('a')+pol(x)
            out+=v*pol('b')**j
        return out
    def gcd(self,eqs):
        g=self.ring.zero
        for v in sorted(eqs,key=lambda f:sum(f.deg())):
            g=g.gcd(self.get(v))
            if g and g.degree()==0:break
        return g.monic() if g else g
    def strip(self,g,excluded):
        for h in excluded:
            u=self.get(h)
            if not u:return self.ring.one
            while g:
                d=g.gcd(u)
                if d.degree()==0:break
                g=g.exquo(d)
        return g
