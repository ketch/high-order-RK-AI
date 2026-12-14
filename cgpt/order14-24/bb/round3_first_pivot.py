"""Characteristic-zero component and trace certificate on the ordinary first pivot."""
import sympy as sp

from late_pivots import determinant_data
from ordinary_rank import interpolate, matrix
from backward import scales
from round3_components import total
from shape import a,b,pol
from algebra import cof,grid_norm,deflate_norm,factor_a,at_a,value,linear_places
from exceptional_elim import polynomial,test_scale


def at_root(row,num,den,L):
    degree=len(row)-1
    return sum((v*num**i*den**(degree-i) for i,v in enumerate(row)),pol(0)).rem(L)


def run():
    E,_,_,n,opening=determinant_data()
    n=[v/(a*(a-1)) for v in n]
    co=[[v/(a**8*(a-1)**3*b**5) for v in
         interpolate(lambda d:cof(matrix(d)[1:])[j],3)] for j in range(4)]
    t,s,be,u=co
    delta,=[v for v in opening.factors() if total(v)==3]
    def single(poly,deg):
        v,=[f for f in poly.factors() if total(f)==deg]
        return v
    L11=single(E[0],11)
    Tu=grid_norm(E,t)
    L22,L25=[single(Tu,d) for d in (22,25)]
    L3=single(n[-1],3)
    boundaries=[a,b,delta,L11,L22,L25,L3]
    assert len({str(z) for z in boundaries})==len(boundaries)
    assert all(E[-1].rem(z) for z in boundaries)
    assert t[-1].rem(L22) and u[-1].rem(L25)
    # A common affine node of E and u on the degree-25 factor. All four
    # cofactors vanish there, checked in its function field.
    er=list(E)
    for j in (3,2):
        leading=er[j]
        er=[(u[2]*v-(leading*u[k-j+2] if 0<=k-j+2<3 else 0)).rem(L25)
            for k,v in enumerate(er[:j])]
    num,den=-er[0],er[1]
    assert den and all(not at_root(row,num,den,L25) for row in [E,*co])
    for z in (a,b):
        order=lambda v: 0 if v.rem(z) else 1 if (v/z).rem(z) else 2
        assert list(map(order,n))==[0,1,2,2,2,2]
        assert not E[0].rem(z) and E[1].rem(z) and E[3].rem(z)
        assert all(not v.rem(z) for v in t)
        assert all(not r[0].rem(z) for r in co)
    # On the pure direction the high moments are geometric, the cofactor
    # vector specializes to (X,2,0,1)*u, and all entries vanish to order
    # two at D=X in that fibre.
    mod=lambda v:v.rem(delta)
    assert all(not mod(v-n[0]*b**j) for j,v in enumerate(n))
    assert mod(n[0]) and all(not mod(t[i]-b*u[i]) for i in range(3))
    assert all(not mod(s[i]-2*u[i]) for i in range(3))
    assert all(not mod(v) for v in be)
    def deriv_at(row,j):
        from math import comb
        return sum((v*comb(i,j)*b**(i-j) for i,v in enumerate(row) if i>=j),pol(0))
    assert all(not mod(deriv_at(v,j)) for v in [E,*co] for j in (0,1))
    assert mod(deriv_at(E,2)) and mod(deriv_at(u,2))
    print('[X] opening divisors in order k, X, pure, zero D, zero T, zero cofactors, zero n6',
          [total(z) for z in boundaries])

    # Verify the row and scale identities used for the two pure-direction
    # valuations. Variables X,D,s,u and scale c below are independent.
    from scales import inverse_pairing
    X,D,S,U,c,j=sp.symbols('X D S U c j')
    def pure(bridge_D,double_t,Sg,bet,U):
        # Normalized n_j=X^(j-1), multiplied by 2*D*t as in the main input.
        nn=[2*(3*(bridge_D*U+double_t)-bridge_D*Sg)+(bet-3*(4*U-Sg))*X]
        nn.extend(2*bridge_D*double_t*X**i for i in range(6))
        I=inverse_pairing()
        ff=[sum(I[i,k]*nn[k+1]*c**(k+1) for k in range(6)) for i in range(6)]
        p0=sum(f/((i+2)*(i+3)) for i,f in enumerate(ff))-nn[0]
        jf=sum(f/(i+2) for i,f in enumerate(ff))
        q0=(bridge_D*(Sg-2*U)-2*double_t)*nn[0]-(2*(Sg-3*U)+bet)*nn[1]
        q0+=bridge_D*(c*double_t*jf+(U-c*double_t)*ff[0]/56)
        assert sp.expand(q0-54*bridge_D*X*U*c*p0)==0
        for f in (p0,q0):
            assert sp.expand(f.subs(U,0))==0
    pure(D,X*U,2*U,0,U)
    pure(X,X*U,S,2*U-S,U)
    T,Beta=sp.symbols('T Beta')
    recurrence=j*(j-1)*X*T+j*(X*S-(j+1)*(X*U+T))*X+((j+1)*((j+2)*U-S)-Beta)*X**2
    assert sp.expand(recurrence-(2*j*X*(X*U-T)+(2*U-S-Beta)*X**2))==0
    charges=[82,82,50,7,7,19,3]
    assert sum(total(L)*m for L,m in zip(boundaries,charges))==1029

    # Rational line k=2X+3. The in-memory FLINT variables below are
    # a=X and b=D. Substitute before forming the two large resultants.
    def line(v):
        w=v.rem(a-2*b-3)
        return pol(str(w).replace('b','a'))
    def node(row):
        return sum((line(v)*b**i for i,v in enumerate(row)),pol(0))
    e=node(E)
    tt,ss,bb,uu=map(node,co)
    moments=list(map(line,n))
    n0=2*(3*(b*uu+tt)-b*ss)*moments[0]+(bb-3*(4*uu-ss))*moments[1]
    nn=[n0]+[2*b*tt*z for z in moments]
    P,Q,contents=scales(b,tt,ss,bb,uu,nn)
    assert all(v.deg()==(0,0) and v for v in contents)
    R=grid_norm(P,Q)
    assert R.deg()==(300,57) and e.deg()==(13,3)
    predicted=[line(z) for z in boundaries]
    assert all(v.deg()[0]==total(z) for v,z in zip(predicted,boundaries))
    assert all(len(factor_a(v))==1 and factor_a(v)[0][0].deg()==v.deg() for v in predicted)
    residual,orders=deflate_norm(e,R,predicted)
    assert list(orders)==charges
    ((H,mult),)=factor_a(residual)
    assert mult==1 and H.deg()==(612,0)
    print('[X] exact degree-1641 line norm, boundary orders',charges,
          'remaining irreducible factor of degree 612 with multiplicity one',flush=True)
    p,X0,D0=1009,7,463
    assert X0 in linear_places(H,p)
    assert all(value(z,X0,0,p) for z in predicted)
    ev=lambda v:polynomial(at_a(v,X0,p),p)
    ee,rr=ev(e),ev(R)
    assert ee.degree()==3
    g=ee.gcd(rr)
    assert g.degree()==1 and not g.eval(D0)
    guard=line(opening)*b*uu*tt*(b*uu-tt)*(b-a)*(tt-a*uu)
    assert value(guard,X0,D0,p)
    result=test_scale(p,X0,D0,nn,P,Q,(tt,ss,bb,uu),node_value=D0)
    assert result and result[0].startswith('trace nonzero') and result[-1]==1
    print('[X] degree-612 orbit, unique residue node and scale; reflected trace unit',result)
    print('[P,X] ordinary II-beta/II-beta has finitely many physical bridge candidates')


if __name__=='__main__':
    run()
