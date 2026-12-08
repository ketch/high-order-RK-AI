"""Own ball arithmetic: a real number is enclosed in [m-r, m+r]*2^-P with Python integers m, r. Every operation rounds outwards."""
from fractions import Fraction
P=1000
ONE=1<<P
class B:
    __slots__=('m','r')
    def __init__(s,m,r=0): s.m=m; s.r=r
    @staticmethod
    def of(x,rad=0):
        """enclosure of the rational number x, enlarged by the rational number rad >= 0"""
        x=Fraction(x); rad=Fraction(rad); assert rad>=0
        m=(x.numerator<<P)//x.denominator; e=0 if m*x.denominator==(x.numerator<<P) else 1
        return B(m,e+(-((-rad.numerator<<P)//rad.denominator) if rad else 0))
    def __add__(a,b):
        if not isinstance(b,B): b=B.of(b)
        return B(a.m+b.m,a.r+b.r)
    __radd__=__add__
    def __neg__(a): return B(-a.m,a.r)
    def __sub__(a,b):
        if not isinstance(b,B): b=B.of(b)
        return B(a.m-b.m,a.r+b.r)
    def __rsub__(a,b): return B.of(b)-a
    def __mul__(a,b):
        if not isinstance(b,B): b=B.of(b)
        e=abs(a.m)*b.r+abs(b.m)*a.r+a.r*b.r
        return B((a.m*b.m)>>P,(e>>P)+2)            # floor error < 1, e>>P loses < 1
    __rmul__=__mul__
    def has0(a): return abs(a.m)<=a.r
    def inv(a):
        if a.has0(): raise ZeroDivisionError('ball contains 0')
        lo,hi=a.m-a.r,a.m+a.r; N=1<<(2*P); u=N//hi-1; v=N//lo+2   # 1/hi <= 1/y <= 1/lo, lo and hi have the same sign
        assert u<=v; m=(u+v)>>1; return B(m,max(v-m,m-u))
    def __truediv__(a,b):
        if not isinstance(b,B): b=B.of(b)
        return a*b.inv()
    def __rtruediv__(a,b): return B.of(b)*a.inv()
    def mid(a): return Fraction(a.m,ONE)
    def mig(a): return Fraction(max(abs(a.m)-a.r,0),ONE)        # smallest absolute value
    def mag(a): return Fraction(abs(a.m)+a.r,ONE)
    def contains(a,x): return abs(Fraction(x)*ONE-a.m)<=a.r
def dot(x,y):
    s=B(0)
    for a,b in zip(x,y): s=s+a*b
    return s
def solve(M,R):
    """X with M X = R (lists of rows). Success proves that every matrix in the enclosure M is nonsingular."""
    n=len(M); W=[list(M[i])+list(R[i]) for i in range(n)]
    for c in range(n):
        k=max(range(c,n),key=lambda i:abs(W[i][c].m)); W[c],W[k]=W[k],W[c]; f=W[c][c].inv(); W[c]=[x*f for x in W[c]]
        for i in range(n):
            if i!=c:
                g=W[i][c]; W[i]=[x-g*y for x,y in zip(W[i],W[c])]
    return [w[n:] for w in W]
def nonsingular(M):
    n=len(M); solve(M,[[B.of(1)] for _ in range(n)]); return True
if __name__=='__main__':
    import random; random.seed(1); cnt=0
    for t in range(20000):
        def rnd():
            x=Fraction(random.randint(-10**9,10**9),random.randint(1,10**random.randint(1,12))); w=Fraction(1,10**random.randint(1,60)); b=B.of(x,w)
            y=x+w*Fraction(random.randint(-1000,1000),1000); assert b.contains(y); return b,y
        a,x=rnd(); b,y=rnd()
        for z,t_ in ((a+b,x+y),(a-b,x-y),(a*b,x*y)): assert z.contains(t_); cnt+=1
        if not b.has0(): assert (a/b).contains(x/y); cnt+=1
    print('ball arithmetic: %d random operations contain the exact rational result'%cnt)
