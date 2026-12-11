"""Rational control for the off-diagonal six-stage block in the B--B branch."""
import sympy as S

def main():
    A=S.Matrix([[0,0,0],[1,0,0],[0,0,0]])
    C=S.diag(0,0,1)
    D=S.diag(2,2,3)
    ell=S.Matrix([[0,1,-1]])
    u=S.Matrix([1,0,-1])
    target=u*ell
    bridge=S.zeros(3)
    for inds in ((0,1),(2,)):
        for js in ((0,1),(2,)):
            delta=C[js[0],js[0]]-D[inds[0],inds[0]]
            l=A.extract(inds,inds);r=A.extract(js,js)
            def n(v):return l*v+v*r
            z=target.extract(inds,js)
            v=z/delta-n(z)/delta**2+n(n(z))/delta**3
            for i,j in enumerate(inds):
                for k,h in enumerate(js):bridge[j,h]=v[i,k]
    assert A*bridge+bridge*A+bridge*C-D*bridge==target
    print("[X] B--B rational block control, input nodes 0,0,1; output 2,2,3")
    print("   off-diagonal block",bridge.tolist())
if __name__=='__main__':main()

def same_type_control():
    t=S.Symbol("t")
    f=t+t**2
    g=(t-16*t**2+72*t**3-120*t**4+66*t**5)/66
    J=lambda h:S.integrate(h,(t,0,t))
    K=t-27*t**2+225*t**3-825*t**4+1485*t**5-1287*t**6+429*t**7
    ranks=[]
    for h,w in ((f,0),(g,1)):
        M=[(t-w)*h,t*(t-w)*h,(t-w)*J(h),J(J(h)),K]
        A=S.Matrix([[a.expand().coeff(t,i) for a in M] for i in range(1,8)])
        ranks.append((A[:,:4].rank(),A.rank()))
    assert ranks==[(3,4),(4,4)]
    ops=[t*v for v in (f,t*f,J(f),t*t*f,t*J(f))]
    ops += [J(J(f)),t*J(J(f)),J(J(J(f)))]
    assert all(S.integrate(v*g.subs(t,1-t),(t,0,1))==0 for v in ops)
    print("[X] rational A2 middle pair at w=0, all eight moments zero; ranks without/with K",ranks)

if __name__=='__main__':same_type_control()

def boundary_plane_control():
    from math import factorial
    t,y=S.symbols('t y')
    K=t-27*t**2+225*t**3-825*t**4+1485*t**5-1287*t**6+429*t**7
    modulus=S.cancel(K.subs(t,y)/y)
    def reduced(h):
        return S.rem(S.expand(h),modulus,y).expand()
    # y is any root of K/t. The simple node z is zero.
    v=reduced(S.cancel((K-K.subs(t,y))/(t-y)))
    assert v.subs(t,0)==0 and S.gcd(modulus,y)==1
    f=S.integrate(S.cancel(v/t),t)
    assert reduced(v-t*S.diff(f,t))==0
    assert reduced((t-y)*v+y*S.diff(v,t).subs(t,0)*K)==0
    assert S.gcd(modulus,v.coeff(t,5)*v.coeff(t,6))==1
    # Verify the linear recovery from the six opposite moments independently.
    gram=S.Matrix([[S.Rational(factorial(i)*factorial(j),factorial(i+j+2))
                    for i in range(1,7)] for j in range(1,7)])
    coeff=S.Matrix([f.expand().coeff(t,i) for i in range(1,7)])
    moments=gram*coeff
    assert gram.inv()*moments==coeff
    print('[X] B--B boundary scalar identity admits a plane with simple node zero;',
          'inverse moment determinant',gram.det())

if __name__=='__main__':boundary_plane_control()
