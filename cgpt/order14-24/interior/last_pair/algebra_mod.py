"""One finite reduced algebra at a time; split a factor whenever a pivot is a nonunit."""
import ctypes as C
from fractions import Fraction
from functools import cache
import os
lib=C.CDLL(os.environ['LAST_RESIDUE'])
ptr=C.c_void_p
def signature(name, output,*args):
    fn=getattr(lib,name);fn.restype=output;fn.argtypes=list(args);return fn
signature('start',None)()
start=signature('init_res',None,C.c_ulong)
install=signature('set_modulus',None,ptr)
drop=signature('release_res',None,ptr)
load=signature('load_words',ptr,C.c_char_p)
deg=signature('resdegree',C.c_int,ptr)
coef=signature('coefficient',C.c_ulong,ptr,C.c_long)
op=signature('operation',ptr,C.c_char,ptr,ptr)
layer=signature('sq_layer',ptr,ptr,C.c_int)
parse=signature('parse',ptr,C.c_char_p)
evaluate=signature('evaluate_shape',ptr,ptr,ptr)
class Split(Exception):pass
class E:
    def __init__(self,p):self.p=p
    def __del__(self):drop(self.p)
    def __bool__(self):return deg(self.p)>=0
    def __add__(self,b):return E(op(b'+',self.p,elt(b).p))
    __radd__=__add__
    def __sub__(self,b):return E(op(b'-',self.p,elt(b).p))
    def __rsub__(self,b):return elt(b)-self
    def __mul__(self,b):return E(op(b'*',self.p,elt(b).p))
    __rmul__=__mul__
    def __neg__(self):return 0-self
    def inv(self):
        if not self:raise ZeroDivisionError
        v=op(b'i',self.p,self.p)
        if not v:raise Split(E(op(b'g',self.p,current.p)))
        return E(v)
    def __truediv__(self,b):return self*elt(b).inv()
    def __pow__(self,n):
        if not n:return elt(1)
        q=self**(n//2);return q*q*(self if n%2 else 1)
def read(s):return E(load(s.encode()))
@cache
def elt_num(s):
    f=Fraction(s);return read(str(f.numerator*pow(f.denominator,-1,prime)%prime))
def elt(s):return s if isinstance(s,E) else elt_num(s)
def init(p):
    global prime
    prime=p;start(p);elt_num.cache_clear()
def set_ring(m):
    global current
    install(m.p);current=m
def reduced(e):return E(op(b'm',e.p,e.p))
def trim(a):
    a=list(a)
    while a and not a[-1]:a.pop()
    return a
def add(a,b):
    return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
def scale(a,c):return trim([c*v for v in a])
def times(a,b):
    if not a or not b:return []
    r=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,z in enumerate(b):r[i+j]+=v*z
    return trim(r)
def remainder(a,b):
    b=trim(b);w=elt(b[-1]).inv();a=trim(a)
    while len(a)>=len(b):
        a=add(a,[0]*(len(a)-len(b))+scale(b,-w*a[-1]))
    return a
def gcd(a,b):
    while b:a,b=b,remainder(a,b)
    return scale(a,elt(a[-1]).inv()) if a else []
def all_fibres(m,fn):
    set_ring(m)
    try:return [(deg(m.p),fn())]
    except Split as exc:
        z,=exc.args;t=E(op(b'/',m.p,z.p))
        assert min(deg(z.p),deg(t.p))>0
        return all_fibres(z,fn)+all_fibres(t,fn)
