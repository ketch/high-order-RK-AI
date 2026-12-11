import sys, mpmath as mp
sys.path.insert(0,'.')
from ranks import load
mp.mp.dps=110
for fn in sys.argv[1:]:
    A,b=load(fn); n=len(A); c=[mp.fsum(r) for r in A]
    g=[mp.fsum(A[i][j]*c[j] for j in range(n))-c[i]**2/2 for i in range(n)]
    g3=[mp.fsum(A[i][j]*c[j]**2/2 for j in range(n))-c[i]**3/6 for i in range(n)]
    print(fn.split('/')[-1],'max|Ac-c^2/2|=',mp.nstr(max(abs(x) for x in g),3),' support of Ac^2/2-c^3/6:',[i+1 for i in range(n) if abs(g3[i])>1e-40], ' zero-weight stages:',[i+1 for i in range(n) if abs(b[i])<1e-40])
