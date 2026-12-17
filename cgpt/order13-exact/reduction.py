"""Rational seven-coordinate chart for the project's 22-stage RK(13).
H supplies the polynomial/half-tableau operations of checks/order13_nonlinear.
Stage indices of the reflected half in the notes run from 1 to 11.
"""
from fractions import Fraction as F
from math import factorial

R2 = F(185957, 500000)
NAMES = ('a', 'x6', 'x8', 'x10', 'x11', 'h6', 'h9')
FULL = ('a','x6','x8','x9','x10','x11','sL','C','kappa','v',
        'h10','h11','sR','h6','h9','r3','theta')


def solve_fraction(matrix, rhs):
    a = [list(row)+list(b) for row,b in zip(matrix,rhs)]
    n = len(a)
    for j in range(n):
        k = next(i for i in range(j,n) if a[i][j])
        a[j],a[k] = a[k],a[j]
        a[j] = [v/a[j][j] for v in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [v-a[i][j]*w for v,w in zip(a[i],a[j])]
    return [r[n:] for r in a]


GRAM = [[F(factorial(i)*factorial(j),factorial(i+j+1)) for j in range(1,7)]
        for i in range(1,7)]
INV = solve_fraction(GRAM, [[F(i==j) for j in range(6)] for i in range(6)])


def dual(n):
    # Moments on t,...,t^6 -> coefficients of a test polynomial with zero constant.
    return [n[0]*0]+[sum(c*t for c,t in zip(row,n[1:])) for row in INV]


def right_moments(H,C,kappa,v):
    return H.comb((H.one,H.d2(C)), (kappa,H.E2), (v,H.E1))


def reflected_scale(H,f5,dl9,dl10):
    # Work in the rank-two algebra with indeterminate X satisfying
    # m3 X^2 - 2 m4 X + m5 = 0. The second moment condition gives a linear remainder.
    twice = H.J(H.J(f5))
    u = [H.pair(H.mon(j),twice) for j in range(6)]
    m3,m4,m5 = (u[j]/j for j in (3,4,5))
    p,q = -m5/m3,2*m4/m3
    def times(f,g):
        a,b=f
        c,d=g
        return [a*c+p*b*d,a*d+b*c+q*b*d]
    def minus(f,g): return [a-b for a,b in zip(f,g)]
    def scale(t,f): return [t*v for v in f]
    one,X = [H.one,H.z],[H.z,H.one]
    powers = [one,X]
    for _ in range(3): powers.append(times(powers[-1],X))
    rhs = [[-sum((j*(j-1)*f[j]*powers[j-2][k] for j in range(2,7)),H.z)
            for k in range(2)] for f in (dl9,dl10)]
    kap,v = H.solve([[2*f[2],f[1]] for f in (dl9,dl10)],rhs)
    A = [-2*m4,3*m3]
    B = minus(scale(m4,X),scale(m3,powers[2]))
    left = minus(scale(u[1],powers[3]),times(A,[1+kap[0],kap[1]]))
    right = minus(minus(scale(u[2],powers[3]),scale(2,times(X,A))),scale(2,B))
    r0,r1 = minus(scale(2,times(kap,left)),times(v,right))
    return -r0/r1


def join_coordinates(H, args):
    a,x6,x8,x10,x11,h6,h9 = args
    p,q = x6/a,x8/a
    p2 = p*p
    x9 = a*p*(6*p2*q-6*p2-15*p*q+14*p+11*q-10)/(
        6*p2*p*(q-1)-15*p2*(q-1)+10*p*q-11*p+q)
    # Only the rows up to stage 10 are used here. The provisional stage 11
    # is omitted to avoid introducing superfluous pivots in the definition.
    ql,q2,_ = H.qq(a)
    I = H.J(q2)
    t7 = H.ev(I,x6)/H.ev(I,a)
    t8 = (H.ev(I,x8)-(x8-x6)*H.ev(ql,x8)*H.ev(ql,x8))/H.ev(I,a)
    def evaluation_difference(x,t):
        return [H.z]+[u-t*v for u,v in zip(H.powers(x,6)[1:],H.powers(a,6)[1:])]
    n7,n8 = evaluation_difference(x6,t7),evaluation_difference(x8,t8)
    V8 = H.kernel([n7,n8],5)
    constraints = [H.J(f) for f in V8]+[H.sh(f,x9) for f in V8]
    n9 = H.functional(constraints[:5],{6:H.one})
    u1,u2 = H.kernel([n7,n8,n9],5)
    n10 = H.functional([H.J(u1),H.J(u2),H.sh(u1,x10),H.sh(u2,x10)],
                       {1:H.one,6:H.z})
    def common_five(row,f,g):
        y,x = H.ap(row,g),H.ap(row,f)
        return [y*u-x*v for u,v in zip(f,g)]
    f5 = common_five(n10,u1,u2)
    # n9' pairs to zero with n9,n10. The unknown moments v,2+2*kappa
    # enter linearly, regardless of h9.
    dl9,dl10 = dual(n9),dual(n10)
    C = reflected_scale(H,f5,dl9,dl10)
    d2 = H.d2(C)
    kappa,v = [r[0] for r in H.solve([[2*f[2],f[1]] for f in (dl9,dl10)],
                                      [[-H.ap(d2,f)] for f in (dl9,dl10)])]
    nr7 = H.comb((H.one,H.d1(C)),(kappa,H.E1))
    nr9 = right_moments(H,C,kappa,v)
    f,g = H.kernel([nr7,d2,nr9],5)
    n11 = H.functional([H.J(f5),H.sh(f5,x11),dual(nr9)],{1:H.z,3:H.one,6:H.z})
    dl11 = dual(n11)
    nr10 = H.functional([H.J(f),dl9,dl10,dl11],{1:H.one,6:H.z})
    h10 = H.ap(nr10,[H.z]+f)/H.ap(nr10,f)
    join1 = H.ap(nr10,H.J(g))
    join2 = H.ap(nr10,H.sh(g,h10))
    rf5 = common_five(nr10,f,g)
    nr11 = H.functional([dl9,dl10,dl11],{1:H.z,3:H.one,6:H.z})
    h11 = H.ap(nr11,[H.z]+rf5)/H.ap(nr11,rf5)
    left = [a,x6,x8,x9,x10,x11,n11[2]]
    right = [C,kappa,v,h10,h11,nr11[2]]
    return left,right,[join1,join2]


def mix_defect_row(H,R,S,i):
    rows = [r for r,_ in R.rows]
    eta,tr = S['eta'],S['tr']
    tau = [t/e for t,e in zip(tr,eta)]
    E0 = H.ap(rows[i],tau)
    coeff = (tau[3]-tau[4])*(eta[4]*rows[i][3]-eta[3]*rows[i][4])
    u = -E0*eta[3]/(coeff-E0*eta[4])
    return u/(1+u)


def build(H,args,entries=False):
    left,right,equations = join_coordinates(H,args)
    h6,h9 = args[-2:]
    L = H.left_half(left[0]*F(1,3),left)
    def reflected(r3,angle):
        R = H.right_half(right,[h6,h9,r3,angle],H.Q(R2))
        return R,H.join(L,R)
    ra,rb = H.Q(F(1,5)),H.Q(F(1,4))
    _,sa = reflected(ra,H.z)
    _,sb = reflected(rb,H.z)
    ta,tb = sa['tr'][0],sb['tr'][0]
    r3 = (ta-tb)/(ta/rb-tb/ra)
    R,S = reflected(r3,H.z)
    theta = mix_defect_row(H,R,S,1)
    R,S = reflected(r3,theta)
    E,HH,MM = H.tree_equations(L,R,S)
    # Every zero of the original chart satisfies all six E rows. The two
    # opening parameters impose E[0:2]; these three more rows suffice for
    # isolation here. See README for identification with the original zero.
    equations += E[2:5]+[HH,MM]
    full = left+right+[h6,h9,r3,theta]
    if not entries:
        return equations,full
    A,b,c = tableau(H,L,R,S)
    return equations,full,A,b,c


def tableau(H,L,R,S):
    # Monomial equations for the joining block, followed by diagonal scaling.
    pw = [H.powers(c,7) for c in L.c]
    py = [H.powers(y,7) for y in S['y']]
    A = [[H.z]*22 for _ in range(22)]
    for i in range(11):
        A[i][:i] = L.A[i][:i]
    rhs = [[] for _ in range(7)]
    for i in range(11):
        rr = [sum((S['rho'][i][k]*L.A[k][j] for k in range(j+1,11)),H.z)
              for j in range(11)]
        ar = [R.A[j][i] if j>i else H.z for j in range(11)]
        A[21-i][11:] = ar[::-1]
        for j in H.ZL:
            A[21-i][j] = -rr[j]
        for k in range(7):
            left = sum((rr[j]*pw[j][k] for j in H.WL),H.z)
            right = sum((ar[j]*py[j][k]*S['eta'][j] for j in range(11)),H.z)
            rhs[k].append(H.pair(S['f'][i],H.mon(k+1))*F(1,k+1)-left-right)
    out = H.solve(S['V'],rhs)
    for j,row in zip(H.WL,out):
        for i,v in enumerate(row):
            A[21-i][j] = v
    eta = [H.one]*11+S['eta'][::-1]
    A = [[A[i][j]*eta[j]/eta[i] for j in range(i)] for i in range(22)]
    return A,S['b1']+eta[11:],L.c+S['y'][::-1]
