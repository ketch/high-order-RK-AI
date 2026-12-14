"""B degrees in the physical opening scale and bounds for the reflected trace divisor."""
from fractions import Fraction
from itertools import combinations
import sys
import sympy as sp

from shape import pol,a,b,prim
from backward import setup, inverse_pairing
from algebra import grid_norm,value
from regular_b import rat,ar
from ia_curve import build
from ia_finite import normalize
from paired import quantities, dop, pair, J, der, plus, scale, K, matmul


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i*x*determinant([r[:i]+r[i+1:] for r in rows[1:]])
               for i,x in enumerate(rows[0]))


def check_section(f,z,trace):
    # Use homogeneous complementary minors, retaining every scale factor.
    v = dop(f,z)
    monomials = [[0]*i+[1] for i in range(1,7)]
    M = [[pair(q,m) for m in monomials] for q in (f,v,J(f),J(v))]
    for pivot in combinations(range(6),4):
        A = [[r[i] for i in pivot] for r in M]
        delta = determinant(A)
        if delta:
            break
    assert delta
    free = sorted(set(range(6))-set(pivot))
    basis = []
    for j in free:
        n = [ar.elt(0) for _ in range(7)]
        n[j+1] = delta
        for i,k in enumerate(pivot):
            sub = [[M[h][j] if l==i else x for l,x in enumerate(row)] for h,row in enumerate(A)]
            n[k+1] = -determinant(sub)
        assert not any(sum(r[i]*n[i+1] for i in range(6)) for r in M)
        basis.append(n)
    H = [[pair(der(n),q)-n[1]*q[1]*Fraction(1,56) for q in (f,v)] for n in basis]
    T = [[pair([0]+der(n),q) for q in (f,v)] for n in basis]
    d = determinant(H)
    assert d
    L = matmul(T,[[H[1][1],-H[0][1]],[-H[1][0],H[0][0]]])
    S = []
    for n,r in zip(basis,L):
        Ln = plus(scale(basis[0],r[0]),scale(basis[1],r[1]))
        sn = plus(scale(plus([0]+der(n),n),d),plus(scale(der(Ln),-1),scale(der(K),Ln[1])))
        S.append([sn[i+1] for i in free])
    LS = matmul(L,S)
    t,b = S[0][0]+S[1][1],LS[0][0]+LS[1][1]
    section = delta*((b-t*L[0][0])*(b-t*L[1][1])-t*t*L[0][1]*L[1][0])
    assert section and not (section-d**4*delta**3*trace)
    return [i+1 for i in pivot]


def by_node(rows):
    x,y = sp.symbols('a b')
    parts = {}
    for j,v in enumerate(rows):
        for (i,d),u in sp.Poly(str(v).replace('^','**'),x,y).terms():
            parts[d] = parts.get(d,pol(0))+pol(u)*a**i*b**j
    return [parts.get(i,pol(0)) for i in range(max(parts)+1)]


def bounds(row):
    return tuple(max(v.deg()[i] for v in row if v) for i in range(2))


def run(state):
    prime = 1009
    ar.init(prime)
    ar.set_ring(ar.read('0 1'))
    if state == 'Ia':
        A,D,c = 2,802,320  # (D,T,c) in this state
        moments,s,beta,P,Q,_,_ = build()
        vals = []
        for j in range(1,7):
            h,d = normalize(moments[j])
            v = h*((a**2*b**2)/d)
            assert v.deg()[0] <= 2 and v.deg()[1] <= 2
            vals.append(value(v,A,D,prime))
        T = D
        df,dz = 2*18+2*36+5*18,36+18
    elif state == 'IIb':
        from round4_line import setup as line_setup
        from exceptional_elim import polynomial
        e,projection,guard,pivots = line_setup()
        A,D = 7,463  # k=2X+3, X=7
        pars,n,P,Q,_,_ = pivots[0]
        ev = lambda v:value(v,A,D,prime)
        pp,qq = [polynomial([ev(v) for v in row],prime) for row in (P,Q)]
        g = pp.gcd(qq)
        assert pp.degree()==6 and qq.degree()==7 and g.degree()==1
        c = -int(g.monic().nth(0))%prime
        T = ev(pars[0])*pow(ev(pars[-1]),-1,prime)%prime
        vals = [ev(v) for v in n[1:]]
        dD = 13*(18*7+29*6)
        dc = 3*18*29+13*3*29+13*18*6
        df,dz = 7*612+5*dc,11*612+2*dD+dc
    else:
        A,D,c = (3,28,559) if state == 'Ib' else (3,33,440)
        _,pars,n,P,Q,_ = setup(state)
        R = grid_norm(by_node(P),by_node(Q))
        fs = R.factors()
        curve, = [v for v in fs if v.deg()[0] and v.deg()[1]]
        assert R.deg()==(219,54) and curve.deg()==(72,54)
        assert not value(curve,A,c,prime) and all(value(v,A,c,prime) for v in fs if v-curve)
        n,g = prim(n[1:])
        pair,g = prim([pars[0],pars[-1]])
        assert bounds(n)==(8,3) and bounds(pair)==(5,2)
        vals = [value(v,A,D,prime) for v in n]
        t,u = [value(v,A,D,prime) for v in pair]
        T = t*pow(u,-1,prime)%prime
        df,dz = 8*54+3*90+5*72,5*54+2*90+72
        print('[X]',state,'opening/scale projection has a unique mixed irreducible factor (72,54); total resultant (219,54)')
    I = inverse_pairing()
    f = [ar.elt(0)]+[ar.elt(sum(rat(I[i,j],prime)*vals[j]*c**j for j in range(6))%prime) for i in range(6)]
    membership,tr = quantities(f,1-c*T,0)
    assert not any(membership) and tr
    pivot = check_section(f,1-c*T,tr)
    print('[X] cleared trace agrees after multiplying by det(H)^4 and delta^3; pivot columns',pivot)
    print('[P,X]',state,'trace nonzero with basis f,D_z f at',prime,A,D,c,
          'degree bounds for f,z and the extended trace',df,dz,26*(2*df+dz))


if __name__=='__main__':
    run(sys.argv[1])
