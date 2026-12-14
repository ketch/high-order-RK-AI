"""Thin interface to FLINT bivariate rational arithmetic, and small determinants."""
import ctypes as C
from fractions import Fraction
from functools import cache, reduce
from itertools import combinations
import os

lib=C.CDLL(os.environ['INTERIOR_POLY'])
pointer=C.c_void_p
def function(name, result, *args):
    op=getattr(lib,name)
    op.restype=result
    op.argtypes=list(args)
    return op
parse=function('parse',pointer,C.c_char_p)
free=function('clearpoly',None,pointer)
calc=function('calc',pointer,C.c_char,pointer,pointer)
show=function('show',pointer,pointer)
release=function('release',None,pointer)
zero=function('iszero',C.c_int,pointer)
factor=function('factors',C.POINTER(pointer),pointer,C.POINTER(C.c_int))
free_list=function('free_list',None,C.POINTER(pointer))
degree=function('degree',C.c_long,pointer,C.c_int)
function('start',None)()
class Poly:
    def __init__(self,p):self.p=p
    def __del__(self):free(self.p)
    def __str__(self):
        s=show(self.p);v=C.string_at(s).decode();release(s);return v
    def __bool__(self):return not zero(self.p)
    def op(self,op,v):return Poly(calc(op,self.p,pol(v).p))
    def __add__(self,v):return self.op(b'+',v)
    __radd__=__add__
    def __sub__(self,v):return self.op(b'-',v)
    def __rsub__(self,v):return pol(v).op(b'-',self)
    def __mul__(self,v):return self.op(b'*',v)
    __rmul__=__mul__
    def __truediv__(self,v):return self.op(b'/',v)
    def __neg__(self):return 0-self
    def __pow__(self,n):
        if n==0:return pol(1)
        v=self**(n//2);return v*v*(self if n%2 else 1)
    def gcd(self,v):return self.op(b'g',v)
    def rem(self,v):return self.op(b'%',v)
    def deg(self):return tuple(degree(self.p,i) for i in range(2))
    def factors(self):
        if not self:raise ValueError('zero polynomial')
        n=C.c_int();v=factor(self.p,C.byref(n));a=[Poly(v[i]) for i in range(n.value)];free_list(v);return a
@cache
def constant(s):return Poly(parse(s.encode()))
def pol(u):return u if isinstance(u,Poly) else constant(str(u))
def prim(v):
    h=reduce(lambda x,y:pol(x).gcd(y),v,pol(0))
    return ([pol(u)/h for u in v],h) if h else (v,h)
def det(m):
    if not m:return pol(1)
    @cache
    def d(cols):
        if not cols:return pol(1)
        r=m[len(m)-len(cols)]
        return sum(((-1)**i*r[j]*d(cols[:i]+cols[i+1:]) for i,j in enumerate(cols) if r[j]),pol(0))
    return d(tuple(range(len(m))))
def cof(rows):
    return [(-1)**j*det([v[:j]+v[j+1:] for v in rows]) for j in range(len(rows)+1)]
def pad(v,n):return list(v)+[pol(0)]*(n-len(v))
def jj(v):return [pol(0)]+[a*Fraction(1,j+2) for j,a in enumerate(v)]
def tt(v):return [pol(0)]+list(v)
def dot(a,b):return sum((x*y for x,y in zip(a,b)),pol(0))
def combine(a,b,x,y):return [x*u+y*v for u,v in zip(a,b)]
def qcols(v):
    return [pad(r,7) for r in (v,tt(v),tt(tt(v)),jj(v),tt(jj(v)),jj(jj(v)))]
slice_poly=function('slice',C.c_int,pointer,C.c_long,C.c_long,C.POINTER(C.c_long),C.c_long)
def at_a(poly,a,p):
    n=max(1,poly.deg()[1]+1)
    buf=(C.c_long*n)()
    if not slice_poly(poly.p,a%p,p,buf,n):raise ArithmeticError('choose another prime')
    return list(buf)
def horner(coeff,b,p):
    v=0
    for u in reversed(coeff):v=(v*b+u)%p
    return v
def value(f,a,b,p):return horner(at_a(pol(f),a,p),b,p)

root_list=function('simple_roots',C.c_int,pointer,C.c_long,C.POINTER(C.c_long))
def linear_places(u,p):
    buf=(C.c_long*(u.deg()[0]+1))()
    n=root_list(u.p,p,buf)
    return sorted(buf[:n]) if n>=0 else []

brem=function('brem',pointer,pointer,pointer,pointer,pointer,C.POINTER(C.c_long))
def project_remainder(v,g,steps=False):
    # The two output objects must not alias cached constants.
    u,l=Poly(parse(b'0')),Poly(parse(b'0'))
    e=C.c_long();r=Poly(brem(v.p,g.p,u.p,l.p,C.byref(e)))
    return (r,u,l,e.value) if steps else (r,u,l)

factor_a_call=function('factors_a',C.POINTER(pointer),pointer,C.POINTER(C.c_long),C.POINTER(C.c_int))
def factor_a(v):
    n=C.c_int();e=(C.c_long*(v.deg()[0]+1))()
    arr=factor_a_call(v.p,e,C.byref(n))
    out=[(Poly(arr[j]),e[j]) for j in range(n.value)]
    free_list(arr)
    return out

fibre_gcd_call=function('fibre_gcd',pointer,pointer,pointer,pointer)
def fibre_gcd(L,u,v):return Poly(fibre_gcd_call(L.p,u.p,v.p))

scale_res_call=function('scale_resultant',pointer,C.POINTER(pointer),C.c_long,C.POINTER(pointer),C.c_long)
def scale_resultant(F,H):
    v=(pointer*len(F))(*(z.p for z in F));w=(pointer*len(H))(*(z.p for z in H))
    return Poly(scale_res_call(v,len(F),w,len(H)))

grid_call=function('grid_norm',pointer,C.POINTER(pointer),C.c_long,C.POINTER(pointer),C.c_long)
def grid_norm(F,H):
    v=(pointer*len(F))(*(z.p for z in F));w=(pointer*len(H))(*(z.p for z in H))
    return Poly(grid_call(v,len(F),w,len(H)))
field_eval_call=function('fibre_eval',pointer,pointer,pointer,pointer)
def fibre_eval(L,v,x):return Poly(field_eval_call(L.p,v.p,x.p))
deflate_call=function('deflate_norm',pointer,pointer,pointer,C.POINTER(pointer),C.c_long,C.POINTER(C.c_long))
def deflate_norm(C0,R,boundaries):
    v=(pointer*len(boundaries))(*(z.p for z in boundaries))
    exps=(C.c_long*len(boundaries))()
    q=Poly(deflate_call(C0.p,R.p,v,len(boundaries),exps))
    return q,list(exps)
