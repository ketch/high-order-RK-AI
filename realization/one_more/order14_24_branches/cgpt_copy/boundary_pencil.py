"""Coefficient matrices for the two-end B--B test. Inputs are local tail polynomials."""
from math import factorial
import sympy as S

t=S.Symbol('t')
K=t-27*t**2+225*t**3-825*t**4+1485*t**5-1287*t**6+429*t**7


def pair(a,d):
    return sum(x*y*S.Rational(factorial(i)*factorial(j),factorial(i+j+1))
               for (i,),x in S.Poly(a,t).terms() for (j,),y in S.Poly(d,t).terms())


def J(a):
    return S.integrate(a,(t,0,t))


def pencil(f):
    df=S.diff(f,t)
    return t*df,df.subs(t,0)*S.diff(K,t)-df


def local_matrix(f,z):
    v,w=pencil(f)
    u=v+z*w
    reduced=lambda v:S.diff(v,t).subs(t,0)*K-v
    columns=[t*u,reduced(u),t*f,reduced(f),-J(f)]
    return S.Matrix([[S.expand(col).coeff(t,i) for col in columns] for i in range(2,8)])


def joint_matrix(f,g):
    v,w=pencil(f)
    a,d=pencil(g)
    rows=[[pair(J(f),g),0,0,0]]
    for c in (1,t):
        rows.extend([[pair(c*f,g),0,0,0],
                     [pair(c*v,g),pair(c*w,g),0,0],
                     [pair(c*f,a),0,pair(c*f,d),0],
                     [pair(c*v,a),pair(c*w,a),pair(c*v,d),pair(c*w,d)]])
    return S.Matrix(rows)


def opposite_plane(f,z):
    """At a B--B solution the four rational moment rows have rank four."""
    v0,v1=pencil(f)
    fields=(f,t*f,J(f),v0+z*v1)
    return S.Matrix([[pair(p,t**j) for j in range(1,7)] for p in fields])


def displacement_matrices(left,right):
    H=S.Matrix([[pair(S.diff(a,t),d)-S.diff(a,t).subs(t,0)*S.diff(d,t).subs(t,0)/56
                 for d in right] for a in left])
    T=S.Matrix([[pair(t*S.diff(a,t),d) for d in right] for a in left])
    return H,T


def check():
    f=t+t**3-t**6
    g=2*t+3*t**2+t**5
    z,w,y,s,d=S.symbols('z w y s d')
    v0,v1=pencil(f)
    h0,h1=pencil(g)
    v=v0+z*v1
    h=h0+w*h1
    lhs=joint_matrix(f,g)*S.Matrix([1,z,w,z*w])
    expected=[pair(J(f),g)]+[pair(c*p,q) for c in (1,t)
                              for p,q in ((f,g),(v,g),(f,h),(v,h))]
    assert all(S.expand(a-b)==0 for a,b in zip(lhs,expected))
    actual=v+s*f
    rel=(t-y)*actual+y*S.diff(actual,t).subs(t,0)*K-d*J(f)
    coeffs=local_matrix(f,z)*S.Matrix([1,y,s,y*s,d])
    assert S.expand(rel-sum(a*t**(i+2) for i,a in enumerate(coeffs)))==0
    assert S.expand(J(v)-(t-z)*f+J(f)-z*S.diff(f,t).subs(t,0)*K)==0
    assert S.expand(pair(v,g)+pair(f,h)+pair(f,g)
                    -(1-z-w)*pair(S.diff(f,t),g)
                    -(z+w)*pair(K,1)*S.diff(f,t).subs(t,0)*S.diff(g,t).subs(t,0))==0
    # Recover the chosen simple-node eigenvalue from an annihilator basis.
    P=opposite_plane(f,2)
    ker=P.nullspace()
    assert len(ker)==2
    dual=[sum(a*t**i for i,a in enumerate(vec,1)) for vec in ker]
    v=v0+2*v1
    H,T=displacement_matrices([f,v],dual)
    assert H.det()!=0 and (T*H.inv())[0,:]==S.Matrix([[2,0]])
    print('[X] nine B--B cross equations and six local coefficient rows checked on test polynomials')


def finite_control():
    p=17
    def reduce_value(a):
        return int(a.p)*pow(int(a.q),-1,p)%p
    def mod(matrix):
        return matrix.applyfunc(reduce_value)
    def reduce_poly(v):
        return sum(reduce_value(a)*t**i for (i,),a in S.Poly(v,t).terms())
    def nullspace(matrix):
        return mod(matrix).to_DM().convert_to(S.GF(p)).nullspace().to_Matrix()
    def operator(left,right):
        H,T=map(mod,displacement_matrices(left,right))
        assert H.det()%p
        return mod(T*H.inv_mod(p))
    # The algebraic control in bridge.py has a degree-one specialization here.
    y=13
    assert int(K.subs(t,y))%p==0
    u=reduce_poly(S.cancel((K-K.subs(t,y))/(t-y)))
    f=reduce_poly(J(S.cancel(u/t)))
    left=[f,u]
    kernel=nullspace(opposite_plane(f,0))
    assert kernel.rows==2
    dual=[sum(int(a)*t**i for i,a in enumerate(kernel.row(j),1)) for j in range(2)]
    assert operator(left,dual)==S.diag(0,13)
    L=operator(dual,left)
    assert sorted(i for i in range(p) if not (L-i*S.eye(2)).det()%p)==[6,9]
    for w,d in ((6,9),(9,6)):
        line=nullspace((L-w*S.eye(2)).T)
        g=reduce_poly(sum(int(line[i])*dual[i] for i in range(2)))
        a,b=pencil(g)
        Sg=operator([g,reduce_poly(a+w*b)],left)
        s=int(Sg[1,0])*pow(d-w,-1,p)%p
        assert mod(joint_matrix(f,g)*S.Matrix([1,0,w,0]))==S.zeros(9,1)
        M=mod(local_matrix(g,w))
        v=mod(M*S.Matrix([1,d,s,d*s,0]))
        assert not nullspace(v.row_join(M[:,-1])).rows
    print('[M] at 17 the kernel recovers nodes 0,13 and reflected 6,9;',
          'both assignments pass nine cross moments and fail the opposite scalar identity')


if __name__=='__main__':
    check()
    finite_control()
