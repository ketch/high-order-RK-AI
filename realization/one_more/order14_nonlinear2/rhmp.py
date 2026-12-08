import numpy as np, os
from mpmath import mp,mpf,factorial
def njit(f): return f
def zeros(s): r=np.empty(s,dtype=object); r.fill(mpf(0)); return r
ONE=mpf(1); TINY=mpf(10)**-15
def solve(M,B):
    M=[list(a)+list(np.atleast_1d(b)) for a,b in zip(M,B)]; n=len(M)
    for c in range(n):
        q=max(range(c,n),key=lambda i:abs(M[i][c])); M[c],M[q]=M[q],M[c]; v=1/M[c][c]; M[c]=[a*v for a in M[c]]
        for i in range(n):
            if i!=c and M[i][c]!=0: f=M[i][c]; M[i]=[a-f*b for a,b in zip(M[i],M[c])]
    r=np.array([a[n:] for a in M],dtype=object); return r if np.ndim(B)>1 else r[:,0]
BE=np.array([[factorial(i)*factorial(j)/factorial(i+j+1) for j in range(9)] for i in range(9)],dtype=object)
def setdps(d):
    global BE,ONE
    mp.dps=d; ONE=mpf(1); BE=np.array([[factorial(i)*factorial(j)/factorial(i+j+1) for j in range(9)] for i in range(9)],dtype=object)
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'rh_src.py')).read())
