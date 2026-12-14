"""Proper opposite-plane cuts on the generic I-beta and II-alpha shape curves."""
from backward import *
from ia_finite import quantities,ar,rat,polynomial,value,at_a
from algebra import linear_places
import sympy as sp

def witness(st,C,pars):
    M,(t,s,beta,u),n,P,Q,extra=pars
    for p0 in sp.primerange(1009,1300):
        p=int(p0);ar.init(p)
        for k in range(2,17):
            spec=polynomial(at_a(C,k,p),p)
            for root,m in spec.ground_roots().items():
                d=int(root)%p
                if m!=1 or d==0:continue
                ev=lambda v:value(pol(v),k,d,p)
                if not (ev(u) and ev(t)):continue
                inv=pow(ev(u),-1,p);T=ev(t)*inv%p;sig=ev(s)*inv%p
                if T==d:continue
                pp=polynomial(list(map(ev,P)),p);qq=polynomial(list(map(ev,Q)),p)
                if pp.degree()!=6 or not pp.nth(0) or qq.degree()!=7:continue
                loc=pp.gcd(qq)
                if loc.degree()!=1:continue
                c=-int(loc.nth(0))%p
                ar.set_ring(ar.read('0 1'));mom=[ev(z) for z in n]
                I=inverse_pairing()
                f=[ar.elt(0)]+[ar.elt(sum(rat(I[i,j],p)*mom[j+1]*c**(j+1)
                     for j in range(6))%p) for i in range(6)]
                try:membership,trace=quantities(f,1-c*T,sig)
                except ZeroDivisionError:continue
                if not any(membership) and trace:
                    print('[X]',st,'proper opposite cut; irreducible',C.deg(),'shape/scale place',p,k,d,c,
                          'membership nonzero',any(map(bool,membership)),'trace nonzero',bool(trace))
                    return
    raise ArithmeticError('no place')

def run(st):
    pars=setup(st);M,(t,s,be,u),n,P,Q,extra=pars
    guard=b*t*u*(a*(a-1) if st=='IIa' else pol(1))
    for v in extra:guard*=v
    # Whole rank-content divisors excluded from this chart are handled by singular_b.
    for v in [extra[0],*extra[2:]]:
        for L in v.factors():assert not (b*t*u*(a*(a-1) if st=='IIa' else 1)).rem(L)
    fs=moving(st)
    for L in fs:
        if L.deg()[1]:
            witness(st,L,pars);continue
        if st=='Ib' and not (2*a*a-6*a+5).rem(L):continue # pure evaluation
        if st=='Ib' and not (a-1).rem(L):
            assert not (t-a*u).rem(L);continue # adjacent beta node
        if st=='IIa' and not (6*a*a-15*a+10).rem(L):
            # n_j=j*k^(j-1) for j>=2; the j=3 row with P!=0 recovers n_1=1.
            assert not (n[1]*2*a-n[2]).rem(L);continue
        # One vertical has both scale degrees drop. Try the genuine degrees.
        A=[v.rem(L) for v in P];B=[v.rem(L) for v in Q]
        while A and not A[-1]:A.pop()
        while B and not B[-1]:B.pop()
        assert A and B
        H=grid_norm(A,B);assert H
        print('[X]',st,'restored vertical',L,'scale degrees',len(A)-1,len(B)-1,
              'univariate D degree',H.deg()[1])
if __name__=='__main__':run(sys.argv[1])
