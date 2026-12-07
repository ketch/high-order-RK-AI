"""Can a system O admissible at e and the transpose of a system admissible at e' be joined to a method of order k+1?
O occupies the first stages, the transposed system O' the last ones. Unknown: the block X = A[O',O], the weights b on O and the column z
on O' (rescaled to 1 afterwards). All caterpillar conditions |w| <= k are linear in these unknowns. Modulo a prime.
Usage: python3 glue_linear_test.py"""
import sys,itertools; sys.dont_write_bytecode=True; sys.path.insert(0,'../lower')
import numpy as np
from build import build,P
from verify import admissible,mulA,Echelon
inv=lambda x:pow(int(x)%P,-1,P)
picard=lambda e:[(1,[[1]]*(i+1)) for i in range(e)]
def solve(e,e2,k,seed=1):
    A1,_=build(picard(e),seed); At,_=build(picard(e2),seed+100)
    n1,n2=len(A1),len(At); c1=A1.sum(1)%P if n1<2 else np.array([int(sum(map(int,r))%P) for r in A1])
    ct=np.array([int(sum(map(int,r))%P) for r in At])
    A2=At.T[::-1,::-1].copy(); c2=(1-ct[::-1])%P; b2=np.ones(n2,dtype=np.int64)
    X={():np.ones(n1,dtype=np.int64)}; pol={():(1,0)}; R={():b2}
    for L in range(1,k+1):
        for w in itertools.product('AC',repeat=L):
            v=X[w[1:]]; X[w]=mulA(A1,v[:,None])[:,0] if w[0]=='A' else v*c1%P
            q,d=pol[w[1:]]; pol[w]=(q*inv(d+1)%P,d+1) if w[0]=='A' else (q,d+1)
            u=R[w[:-1]]; R[w]=mulA(A2.T.copy(),u[:,None])[:,0] if w[-1]=='A' else u*c2%P
    rows=[]
    for w in X:
        q,d=pol[w]; M=np.zeros((n2,n1),dtype=np.int64)
        for i,l in enumerate(w):
            if l=='A': M=(M+R[w[:i]][:,None]*X[w[i+1:]][None,:])%P
        rows.append(np.concatenate([X[w],R[w],M.ravel(),[q*inv(d+1)%P]]))
    for s in range(n2):                         # X 1 + A2 z = C2 z
        M=np.zeros((n2,n1),dtype=np.int64); M[s]=1; z=A2[s].copy(); z[s]=(z[s]-c2[s])%P
        rows.append(np.concatenate([np.zeros(n1,dtype=np.int64),z,M.ravel(),[0]]))
    S=Echelon(len(rows[0])); S.add(np.array(rows)); m=len(rows[0])-1
    return n1,n2,len(rows),m,len(S.piv),(m not in S.piv)
for e,e2 in [(0,0),(1,0),(1,1),(2,1),(2,2),(3,2),(3,3)]:
    for k in (e+e2,e+e2+1,e+e2+2):
        print("e",e,"e'",e2,"k",k,"-> n1,n2,equations,unknowns,rank,solvable:",solve(e,e2,k),flush=True)
