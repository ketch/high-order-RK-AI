"""Family of NOTES.md, Theorem 1: k = M(M+1)/2, n = 1 + M(M+1)(4M-1)/6.  Usage: python3 test_family.py Mmax [Mmin]
Checks from the definitions (verify.py): admissible at k; weights b; order k+1 on words; Theorem 1 of ../../superlinear/PROOF.md."""
import sys,time,random,math,numpy as np
from build import build,P; from verify import admissible,mulA
def poly_int(w):                    # integral over [0,1] of w(J,t)1 (w applied right to left)
    v=1
    for d,ch in enumerate(reversed(w)):
        if ch=='A': v=v*pow(d+1,-1,P)%P
    return v*pow(len(w)+1,-1,P)%P
for M in range(int(sys.argv[2]) if len(sys.argv)>2 else 1,int(sys.argv[1])+1):
    t=time.time(); plan=[(m,[list(range(2*m-1,0,-1))]) for m in range(1,M+1)]
    A,k=build(plan,seed=M); n=len(A); assert k==M*(M+1)//2 and n==1+M*(M+1)*(4*M-1)//6; tb=time.time()-t
    extra=1; out,S,c=admissible(A,k+extra)
    assert all(ok for d,ok in out[:k+1]) and len(set(c.tolist()))==n
    first_fail=next((j for j,(d,ok) in enumerate(out) if not ok),None)
    d=[e-(j+1) for j,(e,ok) in enumerate(out[:k+1])]
    for j in range(k-1):
        D=d[j+2]-d[j]; assert j+1<=D*D+3*D+1
    out2,S2,_=admissible(A,k)
    iv=np.array([pow(i+1,-1,P) for i in range(k+1)],dtype=np.int64); b=np.zeros(n,dtype=np.int64)
    for r,p in zip(S2.R,S2.piv): b[p]=int(sum(int(x)*int(y)%P for x,y in zip(r[n:],iv))%P)
    rnd=random.Random(5); X=[]; W=[]
    for L in list(range(k+1))+[k]*30:
        W.append(''.join(rnd.choice('AC') for _ in range(L)))
    W+=['C'*k,'A'*k,'A'*(k//2)+'C'*(k-k//2),'C'*(k//2)+'A'*(k-k//2)]
    for w in W:
        x=np.ones((n,1),dtype=np.int64)
        for ch in reversed(w): x=mulA(A,x) if ch=='A' else x*c[:,None]%P
        assert int(sum(int(u)*int(v)%P for u,v in zip(b,x[:,0]))%P)==poly_int(w),w
    p=k+1
    print(f"M={M} k={k} stages={n} dimE_k={out[k][0]} order p={p}; first degree not admissible {first_fail}; "
          f"Euler extrapolation {p*(p-1)//2+1}; ((p-1)^2+7)/4={((p-1)**2+7)/4}; n/k^1.5={n/k**1.5:.3f}; build {tb:.1f}s total {time.time()-t:.1f}s",flush=True)
