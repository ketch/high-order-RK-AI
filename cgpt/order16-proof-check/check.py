"""Exact prefix identities and numerical consistency checks for the 29-stage bound."""
from pathlib import Path
import sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'realization/checks/order16_end'))
import dims

t, k = sp.symbols('t k')
J = lambda f: sp.integrate(sp.expand(f), (t, 0, t))
K = sp.expand(t*sp.jacobi(7, 1, 1, 2*t-1)/8)


def exact():
    L = sp.cancel(K/t)
    assert L.subs(t, 1)==1 and L.subs(t, 0)==-1
    assert all(J(t**(j+1)*(1-t)*L).subs(t,1)==0 for j in range(7))
    assert all(K.coeff(t,j)!=0 for j in range(1,9))
    assert sp.gcd(K,J(K))==t and J(K).subs(t,1)==sp.Rational(1,72)
    print('Endpoint normalization, seven orthogonalities, integral and gcd verified.')
    def matrix(q):
        fs=[q,t*q,t*t*q,J(q),t*J(q),J(J(q))]
        return sp.Matrix([[sp.expand(f).coeff(t,j) for j in range(1,7)] for f in fs])
    m=matrix(t**2*(t-1)**2)
    assert m.nullspace()==[sp.eye(6)[:,0]]
    m=matrix(t*(t-1)*(t-sp.Rational(1,2))*(t-k))
    F=18*k**3-39*k**2+25*k-3
    assert sp.factor(m.det())== -k**2*F/691200 and sp.Poly(F,k).is_irreducible
    red=lambda f:sp.rem(sp.expand(f),F,k)
    for omit in range(6):
        r=m.copy()
        r.row_del(omit)
        v=[red((-1)**j*r[:,[l for l in range(6) if l!=j]].det()) for j in range(6)]
        if any(v): break
    assert all(v) and all(red(x)==0 for x in m*sp.Matrix(v))
    a=[c/sp.factorial(j) for j,c in enumerate(v,1)]
    xi=(36*k*k-63*k+45)/17
    theta=(-252*k*k+492*k-213)/17
    assert red(a[1]**2-a[2]*a[0])!=0 and red(xi)!=0 and red(theta+1)!=0
    assert all(red((j+1-theta)*a[j-1]-xi*a[j-2])==0 for j in range(2,7))
    print('Quartic tests: rank 5 in opening I; determinant and cubic-field kernel verified in II.')


def controls():
    methods={
        14:'realization/one_more/order14_nonlinear2/methods/s25_p14_first.txt',
        15:'realization/checks/order15_28/cert_s28_p15.txt',
        16:'realization/one_more/order16_31/methods/s31_p16_first.txt',
        20:'cgpt/certify-17-20-23/s47-p20.txt',
        21:'cgpt/priority-work/s52-p21.txt',
        22:'cgpt/priority-work/s56-p22.txt',
        23:'cgpt/certify-17-20-23/s60-p23.txt'}
    print('Numerical controls: p n end d5 d6 d7 d8 dimU5(11) K-increment at cut 15 / penultimate')
    mp=dims.mp
    for order,path in methods.items():
        A,b,n=dims.load(ROOT/path)
        c=[mp.fsum(row) for row in A]
        h=max(abs(mp.fsum(b[i]*A[i][j] for i in range(n))-b[j]*(1-c[j])) for j in range(n))
        assert h<mp.mpf('1e-35')
        for end in ('L','R'):
            if end=='R':
                A=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]
                c=[1-x for x in reversed(c)]
            eta=[mp.mpf(1)]*n if end=='L' else list(reversed(b))
            def Av(v):
                return [mp.fdot(zip(r[:i],v[:i])) for i,r in enumerate(A)]
            F={1:[]}; basis=[]; new=[]
            for j in range(2,9):
                cv=[v*x**(j-1) for v,x in zip(eta,c)]
                cand=[[y-x*w/j for y,x,w in zip(Av(cv),c,cv)]]
                for v in new:
                    cand.extend([Av(v),[x*w for x,w in zip(c,v)]])
                new=[]
                for v in cand:
                    if dims.add(basis,v):new.append(basis[-1][1])
                F[j]=[v for _,v in basis]
            kc=[sum(int(K.coeff(t,j))*x**j for j in range(1,9))*v for x,v in zip(c,eta)]
            def restricted(j,m):return [v[1:m] for v in F[j]]
            def incr(m):
                f=restricted(8,m)
                return dims.rank(f+[kc[1:m]])-dims.rank(f)
            f=restricted(5,11)
            ev=[[w*x**j for w,x in zip(eta[1:11],c[1:11])] for j in range(1,6)]
            u5=5-dims.rank(f+ev)+dims.rank(f)
            ds=[len(F[j]) for j in range(5,9)]
            early,last=incr(15),incr(n-1)
            print(order,n,end,*ds,u5,early,last,flush=True)
            if order>=20 and end=='R':
                assert ds==[5,7,9,11] and u5==1 and early==last==1
            assert ds!=[5,7,9,11] or last==1


def order12():
    mp=dims.mp
    print('Order-12 diagnostic: end, dim W, rank(ZW), opposite annihilator tail, rank(endpoint,W,CW,AW), witness max |Zw|')
    for filename in ('s19_p12_smallcoef.txt','s19_p12_minerr.txt'):
        A,b,n=dims.load(ROOT/'realization/one_more/order12_opt/methods'/filename)
        c=[mp.fsum(row) for row in A]
        records=[]
        for side in ('L','R'):
            eta=[mp.mpf(1)]*n if side=='L' else list(reversed(b))
            if side=='R':
                A=[list(reversed(row)) for row in reversed(list(zip(*A)))]
                c=[1-v for v in reversed(c)]
            def av(v):return [mp.fdot(zip(row[:i],v[:i])) for i,row in enumerate(A)]
            def cv(v):return [x*y for x,y in zip(c,v)]
            B=[]; F={1:[]}
            for j in range(2,6):
                x=[w*y**(j-1) for w,y in zip(eta,c)]
                gens=[av(v) for v in F[j-1]]+[cv(v) for v in F[j-1]]
                gens.append([a-b/j for a,b in zip(av(x),cv(x))])
                for v in gens:dims.add(B,v)
                F[j]=[v for _,v in B]
            cols=F[5]+[[w*y**j for w,y in zip(eta,c)] for j in range(6)]
            ker=dims.null(zip(*(v[:9] for v in cols)),len(cols))
            W=[[mp.fdot(zip(co,values)) for values in zip(*cols)] for co in ker]
            W=[[x/max(map(abs,w)) for x in w] for w in W]
            ZW=[[a-b+c for a,b,c in zip(av(av(w)),cv(av(w)),av(cv(w)))] for w in W]
            # Rank is absolute at this point: basis columns of W have norm one.
            rank=dims.rank(ZW)
            E4=F[4]+[[w*y**j for w,y in zip(eta,c)] for j in range(5)]
            endpoint=[mp.mpf(0)]*(n-1)+[mp.mpf(1)]
            seven=dims.rank([endpoint]+W+[cv(w) for w in W]+[av(w) for w in W])
            records.append((side,len(W),rank,seven,max(abs(x) for v in ZW for x in v),
                            dims.rank([v[:9] for v in E4])))
            assert len(W)==2 and rank==1 and seven==5
        for i,(side,dim,rank,seven,witness,_) in enumerate(records):
            tail=19-10-records[1-i][-1]
            assert tail>=1
            print(filename,side,dim,rank,tail,seven,mp.nstr(witness,5))


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions must be enabled.')
    exact()
    controls()
    order12()
