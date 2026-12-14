import sys,os,json
from pathlib import Path
from fractions import Fraction as Q
sys.path.insert(0,'../../interior/last_pair')
import algebra_mod as ar
p=1000003
ar.init(p)
def R(a):return ar.read(' '.join(str(int(j)%p) for j in a or [0]))
def deg(a):return ar.deg(a.p)
def co(a):return [int(ar.coef(a.p,i)) for i in range(deg(a)+1)]
def op(a,b,c):return ar.E(ar.op(c,a.p,b.p))
def gcd(a,b):return op(a,b,b'g')
def rem(a,b):return op(a,b,b'%')
def div(a,b):
 assert not rem(a,b)
 return op(a,b,b'/')
def trim(a):return ar.trim(a)
def diff(a):return R([i*c for i,c in enumerate(co(a))][1:])
def unit(x):
 ar.elt(x).inv()
 return x
def inp(path):
 it=iter(map(int,open(path).read().split()))
 return [[(next(it),next(it),Q(next(it),next(it))) for i in range(next(it))]for _ in range(30)]
def evalp(A,k,x):return sum(v*(k**i*x**j) for i,j,v in A)
def ring(h):
 ar.set_ring(h)
 unit(ar.reduced(diff(h)))
 return ar.reduced(R([0,1]))

