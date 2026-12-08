import numpy as np, math
from numba import njit as _nj
njit=_nj(cache=False,error_model='numpy'); zeros=np.zeros; ONE=1.; TINY=1e-13
@njit
def solve(M,B):
    """Gaussian elimination with partial pivoting; nan for a singular matrix, no exception"""
    n,m=B.shape; M=M.copy(); B=B.copy()
    for c in range(n):
        q=c
        for i in range(c+1,n):
            if abs(M[i,c])>abs(M[q,c]): q=i
        if not abs(M[q,c])>0: B[:]=np.nan; return B
        if q!=c:
            for j in range(c,n): v=M[c,j]; M[c,j]=M[q,j]; M[q,j]=v
            for j in range(m): v=B[c,j]; B[c,j]=B[q,j]; B[q,j]=v
        for i in range(c+1,n):
            f=M[i,c]/M[c,c]
            if f!=0:
                for j in range(c+1,n): M[i,j]-=f*M[c,j]
                for j in range(m): B[i,j]-=f*B[c,j]
    for i in range(n-1,-1,-1):
        for j in range(m):
            v=B[i,j]
            for k in range(i+1,n): v-=M[i,k]*B[k,j]
            B[i,j]=v/M[i,i]
    return B
BE=np.array([[math.factorial(i)*math.factorial(j)/math.factorial(i+j+1) for j in range(9)] for i in range(9)])   # int s^i (1-s)^j
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'rh_src.py')).read())
