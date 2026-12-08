"""Necessary node-polynomial equations for a pth-order extension of a frozen prefix."""
from pathlib import Path
from importlib import import_module
import sys
from math import comb
from mpmath import mp
base = import_module("order15-stage-replacement")
mp.dps = 90
def kernels(A,degree):
    n=A.rows
    # Each vector stores stage samples followed by monomial coefficients of its exact polynomial.
    basis=[]; levels=[]; relations=[]; by_grade=[]
    def insert(v):
        scale=max(abs(t) for t in v)
        if scale < mp.mpf('1e-40'):return
        v=v/scale
        for j,w in basis: v-=v[j]*w
        # Always pivot on a stage if possible. Otherwise store the kernel polynomial.
        j=max(range(n),key=lambda i:abs(v[i]))
        if abs(v[j])<mp.mpf('1e-45'):
            v[:n,:]=mp.matrix(n,1)
            j=max(range(n,v.rows),key=lambda i:abs(v[i]))
            if abs(v[j])<mp.mpf('1e-45'):return
            relations.append(v[n:,:]/v[j])
        v=v/v[j]; basis.append((j,v)); new.append(v)
    for d in range(degree+1):
        new=[]
        if not d: insert(mp.matrix([1]*n+[1]+[0]*degree))
        else:
            for f in levels[d-1]:
                insert(mp.matrix(list(A*f[:n,:])+[0]+[f[n+k]/(k+1) for k in range(degree)]))
            for j in range(1,d//2+1):
                for f in levels[j]:
                    for g in levels[d-j]:
                        poly=[sum(f[n+l]*g[n+k-l] for l in range(k+1)) for k in range(d+1)]
                        insert(mp.matrix([f[i]*g[i] for i in range(n)]+poly+[0]*(degree-d)))
        levels.append(new); by_grade.append(list(relations))
    return by_grade

def moments(g,m):
    return [sum(v/(k+j+1) for k,v in enumerate(g)) for j in range(m+1)]
def necessary(K,m):
    # Row reduce on coefficients of the unknown monic polynomial, constant coefficient first.
    B=[]
    for g in K:
        v=mp.matrix(moments(g,m))
        for j,w in B: v-=v[j]*w
        j=max(range(m),key=lambda a:abs(v[a])) if m else 0
        if m and abs(v[j])>mp.mpf('1e-45'): B.append((j,v/v[j]))
        elif abs(v[m])>mp.mpf('1e-45'):return False,len(B),v[m]
    return True,len(B),0
if __name__=='__main__':
    for name in sys.argv[1:]:
        A,_=base.read(name)
        for n in range(min(28,A.rows),min(28,A.rows)-5,-1):
            m=29-n; d=14-m
            if d<0:continue
            K=kernels(A[:n,:n],d)[-1]
            ok,r,err=necessary(K,m)
            print(Path(name).name,n,m,'dim U',len(K),'compatible',ok,'independent equations',r,'inconsistency',mp.nstr(err,5),flush=True)
