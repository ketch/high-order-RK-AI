"""dim E_k and admissibility for extrapolation of Euler's method and of the explicit midpoint rule (Gragg's starting step). python3 known_constructions.py"""
from tools import *
def chains(kind,ns,total=1):
    """chains with ns[i] stages each (the first one shared), final time of chain i = 1, steps 1/ns[i]"""
    N=1+sum(n-1 for n in ns); A=np.zeros((N,N),dtype=I64); p=1
    for n in ns:
        h=inv(n); ix=[0]+list(range(p,p+n-1)); p+=n-1
        for m in range(1,n):
            if kind=='euler': A[ix[m],ix[:m]]=h
            elif m==1: A[ix[1],0]=h
            else: A[ix[m]]=A[ix[m-2]]; A[ix[m],ix[m-1]]=(A[ix[m],ix[m-1]]+2*h)%P
    return A
def first(A,kmax):
    pr=profile(A,kmax); e=max(j for j,(_,ok) in enumerate(pr) if ok); return e,[x for x,_ in pr[:e+1]]
for k in range(1,9): e,d=first(chains('euler',range(1,k+2)),k+1); print("Euler, chains 1..%d:"%(k+1),"admissible up to",e,"dim E",d); assert e==k and d[-1]==1+k*(k+1)//2
for q in range(1,8):
    A=chains('mid',range(2,2*q+1,2)); e,d=first(A,2*q+1); print(f"midpoint, chains 2,4,..,{2*q}: {len(A)} stages (extrapolation has order {2*q}), admissible up to {e}, dim E {d}")
# long chains: the least number m of step sizes for admissibility at k, all chains long (rank only)
for kind in ('euler','mid'):
    for k in range(1,9):
        for m in range(1,k+2):
            A=chains(kind,[2*k+2+2*i for i in range(m)]); pr=profile(A,k)
            if pr[k][1]: print(kind,"long chains, k =",k,": step sizes needed",m,"dim E_k",pr[k][0]); break
