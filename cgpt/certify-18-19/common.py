"""Polynomial coordinates, reference data and interval root tests."""
from pathlib import Path
import sys
from math import factorial
from fractions import Fraction as F
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(here.parent/'certify-17-20-23'))
from adjoint23 import b,iv,I,J,add,apply,select as select_minor,basis,solve,val,show,newton,krawczyk
from trees16 import square,sqrt
from iv import ten,independent,P
from rank16 import rank_at_least
z=iv(0); one=iv(1)
def t(f):return [z]+f
def times(f,x):return b.mul(f,b.lin(x))
def poly(x):return b.prod([z,one],*[b.lin(i) for i in x])
def inner(g,n):
    return [sum((a*F(factorial(i)*factorial(j),factorial(i+j+1)) for i,a in enumerate(g)),z) for j in range(n+1)]
def scale(f,c):return [a/v for a,v in zip(f,b.pw(c,len(f)-1))]
def shape(k):
    k2=k*k
    u=b.prod([z,one],b.lin(one),b.lin(one/2),b.lin(k))
    h=J(u);e=(72*k*k2-108*k2+12*k+12)/(6*k2*k2-10*k*k2+3*k2)
    return [z,one]+[e*h[i]/(i-1) for i in range(2,6)],h,u
def right_shape(D):
    v=[z,one,z,-2*(D+1),2*(D+1),-3*(D+1)/5]
    return v,J(v)
def table(p):
    s={18:39,19:43}[p]
    lines=(root/f'realization/moderate/explicit{p}two/methods/s{s}_p{p}_first.txt').read_text().splitlines()
    u=list(map(iv,lines[2].split(' = ')[-1].split()))
    hidden=[list(map(iv,part.split(' = ')[-1].split())) for part in lines[3].split(';')]
    A=[[] for _ in range(s)];w=[]
    for line in lines[4:]:
        v=line.split()
        if v[0]=='a':A[int(v[1])-1].append(F(v[3]))
        else:w.append(F(v[2]))
    assert list(map(len,A))==list(range(s)) and len(w)==s
    return A,w,[sum(r) for r in A],u,hidden
# A Krawczyk test differentiates one fixed rational chart throughout its box.
_chart = None
def discrete(key, make):
    if _chart is None:
        return make()
    choices, cursor, recording = _chart
    i = cursor[0]
    cursor[0] += 1
    if recording:
        choices.append((key, make()))
    assert choices[i][0] == key
    return choices[i][1]
def select(rows,rank):
    return discrete(('minor',len(rows),len(rows[0]),rank),lambda:select_minor(rows,rank))
def coordinate(v):
    return discrete(('coordinate',len(v)),lambda:max(range(len(v)),key=lambda i:val(v[i]).mig()))
def isolate(fn,x,steps=1,r='1e-155'):
    x=newton(fn,list(x),steps)
    choices=[]
    def locked(args):
        global _chart
        cursor=[0]
        _chart=(choices,cursor,not choices)
        try:
            result=fn(args)
            assert cursor[0]==len(choices)
            return result
        finally:
            _chart=None
    ok,X=krawczyk(locked,x,iv(r).mag());assert ok=='PASSED'
    return X
def fit(fs,targets,ids=None):
    # Solve an independent square subsystem in the span of the columns fs.
    M=list(zip(*fs));n=len(fs)
    if ids is None:ids=select(M,n)[0]
    return square([M[i] for i in ids],[targets[i] for i in ids])
