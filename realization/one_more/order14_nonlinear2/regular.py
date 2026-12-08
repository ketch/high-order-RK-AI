"""Regularity of the two square systems at a stored method.  regular.py INDEX x6 x8 x10 u v"""
import sys
from finish import *
Y,s,y,r,ry,M=refine(int(sys.argv[1]),sys.argv[2:7],60)
def sv(M,X):
    n=M.rows; N=matrix(n,n)
    for i in range(n):
        q=max(abs(M[i,j])*(abs(X[j])+mpf('.1')) for j in range(n))
        for j in range(n): N[i,j]=M[i,j]*(abs(X[j])+mpf('.1'))/q
    return mp.svd_r(N,compute_uv=False)
_,_,ML=B.L.newton(B.L.resF4,Y,it=1); print('linear system, 9 equations: singular values (scaled)',[mp.nstr(a,3) for a in sv(ML,Y)]); print('five nonlinear equations:',[mp.nstr(a,3) for a in sv(M,y)])
