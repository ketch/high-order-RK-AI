"""II-beta F4 with h proportional to f or to (theta-r)f, for integer r=1..5."""
from rational import *
from algebra import dot,pad,jj
from shapes import a
from functools import reduce

def inputs(R,D):
    k=a
    q=[-k,1+3*k,-3-2*k,pol(2)]
    h=[D*z-R*y for z,y in zip([pol(0)]+q,q+[pol(0)])]
    F=[k**j-k**3*(6*k*k-15*k+10) for j in range(1,6)]
    A=[R**i*D**(5-i) for i in range(6)]
    P=[dot(F[:i],A[:i][::-1]) for i in range(6)]
    ell=jj(jj(q));e=dot(ell,A);p=dot(ell,P)
    N=[p*x-e*y for x,y in zip(A,P)]
    return h,F,N,k*(k-1)*D*e.gcd(p)

def factors(G,guard):
    assert G
    return [z for z in G.factors() if guard.rem(z)]

def check(G,guard,f):
    M=cof(qcols(f))
    for L in factors(G,guard*f[0]*f[-1]):
        if all(not z.rem(L) for z in M):continue
        print('[X] irreducible k factor',L,flush=True)
        for branch in (2,3):
            p,k0,out=certify_factor(branch,L,f,M)
            print('[X] branch',branch,'place',p,k0,'outcomes',out)

def run():
    k=a;v=k*(6*k*k-15*k+10);u=2*k-1
    R=u*k+v; D=u+v
    assert not R.gcd(D).factors()
    h,F,N,guard=inputs(R,D)
    th=[j*v for j,v in enumerate(h,1)]
    assert not dot(F,th)
    check(dot(N,th),guard,h)
    q=[-k,1+3*k,-3-2*k,pol(2)]
    for r in (2,3,4):
        print('[P] Euler resonance',r)
        R,D=q[r-2],q[r-1]
        assert not R.gcd(D).factors()
        h,F,N,guard=inputs(R,D)
        assert not h[r-1]
        v=[pol(0) if j==r else z*Fraction(1,j-r) for j,z in enumerate(h,1)]
        u=-dot(F,v);s=F[r-1]
        assert not factors(u.gcd(s),guard)
        f=[u if j==r else s*z for j,z in enumerate(v,1)]
        G=dot(N,f).gcd(dot(N,jj(f)))
        check(G,guard*s,f)
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    run()
