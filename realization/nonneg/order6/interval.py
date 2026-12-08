"""Vectorized interval arithmetic with outward rounding (IEEE double, every result is widened by one ulp on each side)."""
import numpy as np
dn=lambda a: np.nextafter(a,-np.inf); up=lambda a: np.nextafter(a,np.inf)
class I:
    __slots__=('l','h')
    def __init__(s,l,h=None): s.l=np.asarray(l,float); s.h=s.l if h is None else np.asarray(h,float)
    @staticmethod
    def of(x): return x if isinstance(x,I) else I.q(x)
    @staticmethod
    def q(x):
        """enclosure of an int or Fraction"""
        from fractions import Fraction as F
        f=F(x); v=float(f); return I(v) if F(v)==f else I(dn(v),up(v))
    def __add__(s,o): o=I.of(o); return I(dn(s.l+o.l),up(s.h+o.h))
    __radd__=__add__
    def __neg__(s): return I(-s.h,-s.l)
    def __sub__(s,o): o=I.of(o); return I(dn(s.l-o.h),up(s.h-o.l))
    def __rsub__(s,o): return I.of(o)-s
    def __mul__(s,o):
        o=I.of(o); p=[s.l*o.l,s.l*o.h,s.h*o.l,s.h*o.h]; return I(dn(np.minimum(np.minimum(p[0],p[1]),np.minimum(p[2],p[3]))),up(np.maximum(np.maximum(p[0],p[1]),np.maximum(p[2],p[3]))))
    __rmul__=__mul__
    def sq(s): a,b=s.l*s.l,s.h*s.h; m=np.where((s.l<=0)&(s.h>=0),0.,np.minimum(a,b)); return I(np.maximum(dn(m),0.),up(np.maximum(a,b)))
    def inv(s):
        """1/s; whole line if 0 is in s"""
        z=(s.l<=0)&(s.h>=0)
        with np.errstate(divide='ignore'): return I(np.where(z,-np.inf,dn(1/np.where(z,1.,s.h))),np.where(z,np.inf,up(1/np.where(z,1.,s.l))))
    def meet(s,l,h): return I(np.maximum(s.l,l),np.minimum(s.h,h))
