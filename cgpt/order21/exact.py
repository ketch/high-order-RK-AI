"""Exact arithmetic adapter used by the construction and its component tests."""
from ctypes import CDLL, c_void_p, c_int, c_char_p, string_at
from functools import lru_cache
from types import SimpleNamespace
from math import factorial, prod
from fractions import Fraction
import os
import sys

lib = CDLL(os.environ['RK21_FIELD'])
ptr = c_void_p
for name, args, result in (
    ('start', [], None), ('discard', [ptr], None), ('parse', [c_char_p], ptr),
    ('nonzero', [ptr], c_int), ('coeffs', [ptr], ptr), ('drop_string', [ptr], None),
    *((name, [ptr,ptr], ptr) for name in ('plus','minus','times','quot')),
):
    fn = getattr(lib, name)
    fn.argtypes, fn.restype = args, result
lib.start()

class Element:
    __slots__ = ('ptr',)
    def __init__(self, address): self.ptr = address
    def __del__(self): lib.discard(self.ptr)
    def __bool__(self): return bool(lib.nonzero(self.ptr))
    # The imported rank routines use abs only for pivot and zero tests.
    def __abs__(self): return int(bool(self))
    def __lt__(self, b):
        assert not self
        return 0 < b
    def __gt__(self, b):
        assert not self
        return 0 > b
    def __add__(self, b): return Element(lib.plus(self.ptr, Q(b).ptr))
    __radd__ = __add__
    def __sub__(self, b): return Element(lib.minus(self.ptr, Q(b).ptr))
    def __rsub__(self, b): return Q(b)-self
    def __mul__(self, b): return Element(lib.times(self.ptr, Q(b).ptr))
    __rmul__ = __mul__
    def __neg__(self): return zero-self
    def __truediv__(self, b):
        b = Q(b)
        if not b: raise ZeroDivisionError
        return Element(lib.quot(self.ptr, b.ptr))
    def __rtruediv__(self, b): return Q(b)/self
    def __pow__(self, n):
        if n == 0: return Q(1)
        if n == 1: return self
        a = self**(n//2)
        return a*a*self if n%2 else a*a
    def coefficients(self):
        p = lib.coeffs(self.ptr)
        try: return list(map(Fraction, string_at(p).decode().split()[1:]))
        finally: lib.drop_string(p)

@lru_cache(None)
def integer(i):
    assert isinstance(i,int)
    return Element(lib.parse(('1  '+str(i)).encode()))
def Q(x): return x if isinstance(x, Element) else integer(x)
zero = Q(0)
theta = Element(lib.parse(b'2  0 1'))
alpha = (4851*theta**7-67011*theta**5+321272*theta**3-482316*theta)/298960
s3 = theta-alpha
s7 = (21*alpha**2-7)/2
beta = s3*s7/(21*alpha)
assert not(s3**2-3) and not(s7**2-7) and not(21*beta**2-7+2*s7)
def seed():
    basis = (Q(1),s3,s7,s3*s7,alpha,beta,s7*alpha,s7*beta)
    with open('data/stepanov15_order10.txt') as f:
        entries = [list(map(int,line.split())) for line in f if line.strip()]
    v = [sum((n*x for n,x in zip(row,basis)),zero)/row[-1] for row in entries]
    A = [v[30+i*(i-1)//2:30+i*(i+1)//2] for i in range(15)]
    assert all(not(sum(row,zero)-c) for row,c in zip(A,v))
    return A,v[15:30]

def configure(m):
    ops = SimpleNamespace(fsum=lambda xs:sum(xs,zero),fprod=prod,
                          fdot=lambda x,y:sum((a*b for a,b in zip(x,y)),zero),
                          sqrt=lambda n:{3:s3,7:s7}[n],
                          beta=lambda i,j:Q(factorial(i-1)*factorial(j-1))/factorial(i+j-1),
                          nstr=lambda x,k:'nonzero' if x else '0')
    for name in ('real','parts','second','build20'):
        mod=sys.modules[name]
        mod.mp, mod.mpf, mod.TOL = ops, Q, lambda:1e-12
    m.stepanov=seed
    return ops
