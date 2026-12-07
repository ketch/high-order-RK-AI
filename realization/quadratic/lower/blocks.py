"""Distribution of D_j over the blocks of ../../superlinear/PROOF.md for the family of NOTES.md.  Usage: python3 blocks.py M
Also a negative control: changing one entry of A (and c = A1) destroys admissibility."""
import sys,numpy as np
from build import build,P; from verify import admissible,Echelon
M=int(sys.argv[1]); A,k=build([(m,[list(range(2*m-1,0,-1))]) for m in range(1,M+1)],seed=M); n=len(A)
pE=[];pF=[]
for j in range(k+1):
    out,S,c=admissible(A,j); assert out[j][1]; X=S.R; w=X.shape[1]-n
    Y=np.concatenate([X[:,n:][:,::-1],X[:,:n]],1); R=Echelon(w+n); R.add(Y)
    pE.append(set(S.piv)); pF.append({p-w for p in R.piv if p>=w}); assert len(pE[j])-len(pF[j])==j+1 and pF[j]<=pE[j]
print(" j  delta  j+1  |D_j in N_F|  block sizes |D_j cap I| (nonzero), with f(s)")
for j in range(0,k-1):
    NE=pE[j+2]-pE[j]; NF=pF[j+2]-pF[j]; D=pE[j]-pF[j]; f=2; cur=0; L=[]
    for s in range(n+1):
        if s==n or s in NE or s in NF:
            if cur: assert cur<=f-1; L.append((cur,f))
            cur=0
            if s<n: f+=(s in NF)-(s in NE)
        elif s in D: cur+=1
    assert sum(x for x,_ in L)+len(D&NF)==j+1
    print(f"{j:3d} {len(NF):4d} {j+1:5d} {len(D&NF):6d}     ",L)
life=[sum(s in pE[j] and s not in pF[j] for j in range(k+1)) for s in range(n)]; print("lifetimes up to degree k: mean %.2f, max without stage 1: %d"%(np.mean(life),max(life[1:])))
A2=A.copy(); A2[n//2,1]=(A2[n//2,1]+1)%P; print("control, one entry changed: admissible at k?",admissible(A2,k)[0][k][1])
