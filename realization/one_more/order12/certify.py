"""Rigorous part of the existence proof (linear problems), with interval arithmetic (mpmath iv, outward rounding):
1. Krawczyk test: the reduced system e1=e2=e3=0 has exactly one zero (c,g,x) in a box of radius 1e-40 around the approximation.
2. With these intervals and rational free parameters the construction is carried out; every division is by an interval that does not
   contain 0, all eta_i are nonzero, and the nodes are distinct except c4=c5, c11=c12, c15=c16.
Every quantity that the proof in NOTES.md shows to be zero is tested to be an interval that contains 0.
Run: python3 certify.py"""
import build_exact as B, reduced_exact as R
from mpmath import mp, mpf, iv
mp.dps=110; iv.dps=110
class Iv:
    """interval; abs() returns the smallest absolute value, as a point (used for pivoting and nonzero tests only)"""
    __slots__=("v",)
    def __init__(s,v): s.v=v
    @staticmethod
    def w(o): return o.v if isinstance(o,Iv) else iv.mpf(o)
    def __add__(s,o): return Iv(s.v+Iv.w(o)) if not isinstance(o,Du) else NotImplemented
    __radd__=__add__
    def __sub__(s,o): return Iv(s.v-Iv.w(o)) if not isinstance(o,Du) else NotImplemented
    def __rsub__(s,o): return Iv(Iv.w(o)-s.v)
    def __mul__(s,o): return Iv(s.v*Iv.w(o)) if not isinstance(o,Du) else NotImplemented
    __rmul__=__mul__
    def __truediv__(s,o):
        d=Iv.w(o); assert not (d.a<=0<=d.b),"division by an interval containing 0"; return Iv(s.v/d)
    def __rtruediv__(s,o):
        assert not (s.v.a<=0<=s.v.b),"division by an interval containing 0"; return Iv(Iv.w(o)/s.v)
    def __neg__(s): return Iv(-s.v)
    def __pow__(s,k):
        r=Iv(iv.mpf(1))
        for _ in range(k): r=r*s
        return r
    def lo(s): return mpf(s.v.a)
    def hi(s): return mpf(s.v.b)
    def has0(s): return s.lo()<=0<=s.hi()
    def __abs__(s): return mpf(0) if s.has0() else min(abs(s.lo()),abs(s.hi()))
    def width(s): return s.hi()-s.lo()
class Du:
    """dual number over Iv: value and gradient in (c,g,x)"""
    def __init__(s,v,d): s.v=v; s.d=d
    @staticmethod
    def w(o): 
        if isinstance(o,Du): return o
        o=o if isinstance(o,Iv) else Iv(iv.mpf(o)); return Du(o,[Iv(iv.mpf(0))]*3)
    def __add__(s,o): o=Du.w(o); return Du(s.v+o.v,[p+q for p,q in zip(s.d,o.d)])
    __radd__=__add__
    def __neg__(s): return Du(-s.v,[-p for p in s.d])
    def __sub__(s,o): return s+(-Du.w(o))
    def __rsub__(s,o): return Du.w(o)+(-s)
    def __mul__(s,o): o=Du.w(o); return Du(s.v*o.v,[p*o.v+s.v*q for p,q in zip(s.d,o.d)])
    __rmul__=__mul__
    def __truediv__(s,o): o=Du.w(o); q=s.v/o.v; return Du(q,[(p-q*r)/o.v for p,r in zip(s.d,o.d)])
    def __rtruediv__(s,o): return Du.w(o)/s
    def __pow__(s,k):
        r=Du.w(1)
        for _ in range(k): r=r*s
        return r
    def __abs__(s): return abs(s.v)
def certify(k,rad=mpf(10)**(-40)):
    from mpmath import matrix
    z=B.zero(k,100); mp.dps=110
    box=[Iv(iv.mpf([q-rad,q+rad])) for q in z]; pt=[Iv(iv.mpf(q)) for q in z]
    e=lambda i:[Iv(iv.mpf(1 if j==i else 0)) for j in range(3)]
    one=Du.w(1)
    FX=R.system(*[Du(box[i],e(i)) for i in range(3)],one); Fm=R.system(*pt,Iv(iv.mpf(1)))
    J=[[FX[i].d[j] for j in range(3)] for i in range(3)]
    Y=matrix(3,3)
    for i in range(3):
        for j in range(3): Y[i,j]=(J[i][j].lo()+J[i][j].hi())/2
    Y=Y**-1; Yi=[[Iv(iv.mpf(Y[i,j])) for j in range(3)] for i in range(3)]
    ok=True
    for i in range(3):
        s=pt[i]
        for j in range(3): s=s-Yi[i][j]*Fm[j]
        for j in range(3):
            m=Iv(iv.mpf(1 if i==j else 0))
            for l in range(3): m=m-Yi[i][l]*J[l][j]
            s=s+m*(box[j]-pt[j])
        inside=box[i].lo()<s.lo() and s.hi()<box[i].hi(); ok&=inside
        print("  K(X)_%d has radius %s, inside the box: %s"%(i+1,mp.nstr(s.width()/2,3),inside))
        box[i]=s if inside else box[i]
    assert ok; return box
def nondegenerate(box):
    """conditions without which (e3) would hold trivially: v != 0 (so phi9(t) = v != 0) and t^5-coefficient of P11 != 0 (P10 has none)"""
    d=R.system(*box,Iv(iv.mpf(1)),full=True)
    print("  |v| >=",mp.nstr(abs(d['v']),6)," |coefficient of t^5 in P11| >=",mp.nstr(abs(d['P11'][4]),6)," |kappa| >=",mp.nstr(abs(d['ka']),6))
    assert abs(d['v'])>0 and abs(d['P11'][4])>0 and abs(d['ka'])>0
    for e in d['e']: assert e.has0()
def construct(box,x9,left,right):
    K=B.Field(Iv(iv.mpf(1)),lambda q: (q if isinstance(q,Iv) else Iv(iv.mpf(q))).has0())
    q=lambda t: Iv(iv.mpf(t[0])/t[1])
    c,g,x=box
    lf=[q(t) if t else c/2 for t in left]
    A,b,nod=B.build(K,c,g,x,q(x9),lf,[q(t) for t in right])
    nod=[t if isinstance(t,Iv) else Iv(iv.mpf(t)) for t in nod]
    eq=[(i+1,j+1) for i in range(19) for j in range(i) if (nod[i]-nod[j]).has0()]
    print("  pairs of nodes that may be equal:",eq); assert eq==[(5,4),(12,11),(16,15)]
    w=max((t.width() for t in A.ravel() if isinstance(t,Iv)),default=0); print("  largest width of an entry of A:",mp.nstr(w,3),"; smallest |b_i|:",mp.nstr(min(abs(t) for t in b),3))
    return A,b,nod
if __name__=="__main__":
    for k in (0,1):
        print("zero",k); box=certify(k); print("  c,g,x =",[mp.nstr((t.lo()+t.hi())/2,25) for t in box])
        nondegenerate(box)
        if k==0: A,b,nod=construct(box,(4,5),[(1,4),None,(1,3),(2,5)],[(1,15),(1,9),(2,5),(1,4)])
