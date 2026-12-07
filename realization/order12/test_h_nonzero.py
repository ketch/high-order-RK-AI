"""Lemma test: h != 0 (words span) implies dim Fh_5 >= 6. Numerical ranks in double precision; the singular value gap is printed.
(Large gaps, e.g. 6e-2, mean that the dimension is unreliable.)
For a method A, take b' = b + random element of the left kernel of E_{p-1}; b' satisfies the caterpillar conditions of order p."""
import sys,numpy as np
from test_dims import load,dims,orth
rng=np.random.default_rng(1)
def span(A,D,z,k,tol=1e-8):
    S=z[None]/np.linalg.norm(z)
    for _ in range(k): S,_g=orth(np.vstack([S,S@A.T,S*D]),tol)
    return S
for fn in sys.argv[1:]:
    try: A,b=load(fn)
    except Exception as e: print('skip',fn.split('/')[-1],type(e).__name__); continue
    s=len(b);c=A.sum(1)
    for p in (7,8,9):
        E=span(A,c,np.ones(s),p-1)
        if len(E)>=s: continue
        N=np.linalg.svd(E)[2][len(E):]
        for t in range(2):
            bb=b+rng.normal(size=len(N))@N
            h=bb@A-bb*(1-c)
            Fh,g=dims(A.T[::-1,::-1],(1-c)[::-1],bb[::-1],5,1e-7)
            rk=len(span(A.T[::-1,::-1],(1-c)[::-1],bb[::-1],s))
            print(f"{fn.split('/')[-1][:40]:40s} s={s} p={p} free={len(N)} |h|={abs(h).max():.1e} end col={abs(1-c[-1])<1e-9} rows span {rk} Fh={Fh[1:]} gap {g:.0e}")
