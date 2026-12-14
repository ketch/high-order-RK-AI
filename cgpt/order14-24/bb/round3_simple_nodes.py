"""Reflected-trace certificates when the normalized simple node is an opening node."""
from regular_b import setup,moving
from exceptional_elim import a,b,pol,sp,factor_a,value,at_a,linear_places,polynomial,test_scale
from algebraic import Fibre
from algebra import fibre_gcd


def run(st):
    _,pars,n,P,Q,_=setup(st)
    t,s,be,u=pars
    C,=[v for v in moving(st) if v.deg()[1]]
    baseguard=(a*(a-1)*(2*a*a-6*a+5)*(2*a-5) if st=='Ib'
               else a*(a-1)*(6*a*a-15*a+10)*(a-2))
    nodeguard=b*t*u*(t-b*u)
    if st=='Ib':nodeguard*= (b-a)*(t-a*u)
    for T in [pol(1),pol('1/2')]+([a] if st=='IIa' else []):
        S=t-T*u
        R=C.op(b'r',S)
        assert R
        for L,multiplicity in factor_a(R):
            if not baseguard.rem(L):continue
            test=[C,S]
            if L.deg()[0]<=4:
                field=Fibre(L)
                H=field.strip(field.gcd(test),[nodeguard])
                if H.degree()==0:
                    print('[X]',st,'T=',T,'base',L,'empty exact guarded node gcd')
                    continue
                test=[field.unpack(H)]
            if st=='IIa' and str(T)=='a' and L.deg()[0]==19:
                H=fibre_gcd(L,C,S)
                assert H.deg()[1]==1 and fibre_gcd(L,H,nodeguard).deg()[1]==1
                print('[X] degree-19 node orbit violates the exact bridge guard')
                continue
            found=False
            for p in sp.primerange(1009,6000):
                for x in linear_places(L,p):
                    U=[polynomial(at_a(v,x,p),p) for v in test]
                    if not any(M.degree()==v.deg()[1] for M,v in zip(U,test)):continue
                    H=U[0]
                    for M in U[1:]:H=H.gcd(M)
                    if H.degree()!=1:continue
                    d=int(-H.monic().nth(0))%p
                    if not value(nodeguard,x,d,p):continue
                    ans=test_scale(p,x,d,n,P,Q,pars)
                    if not ans:continue
                    print('[X]',st,'T=',T,'base degree and multiplicity',L.deg()[0],multiplicity,
                          'one residual node; place and scale verdict',ans,flush=True)
                    found=True;break
                if found:break
            assert found,(st,str(T),str(L)[:80])
        print('[X]',st,'full simple-node section excluded at T=',T,flush=True)


if __name__=='__main__':
    import sys
    run(sys.argv[1])
