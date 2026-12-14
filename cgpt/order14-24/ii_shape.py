"""Node equations for the remaining II-beta F2 normalized shape."""
import sympy as S
import os,subprocess
from endpoint_opening import b,k,t,eligible
from endpoint_pair import shape
from shape_multiplicities import multiplicity_bounds
z=S.symbols('z')

def initial():
    f=sum(v*t**i for i,v in enumerate(shape(1,5,b)))
    j=S.integrate(f,t)
    row=S.Matrix([f,t*f,j])
    coeff=row.subs(t,k).cross(row.subs(t,k/2))
    d=S.cancel(row.dot(coeff)/(t*(t-k)*(t-k/2)))
    D=S.Poly(d,t).primitive()[1].clear_denoms(convert=True)[1].as_expr()
    a=t**3*(6*t**2-15*t*k+10*k*k)
    E=S.cancel((k**5*f-a*f.subs(t,k))/(t*k*(t-k)))
    E=S.Poly(E,t).primitive()[1].clear_denoms(convert=True)[1].as_expr()
    R=S.resultant(D,E,t)
    factors=S.factor_list(R)[1]
    assert sorted((S.degree(a,k),n) for a,n in factors)==[(4,3),(21,1)]
    quartic,=[a for a,n in factors if n==3]
    assert S.Poly(quartic,k,b).monic()==S.Poly(S.cancel(f.subs(t,k)/k),k,b).monic()
    print('D E',S.Poly(D,t,k,b).degree_list(),S.Poly(E,t,k,b).degree_list(),
          'resultant',[(S.Poly(q,k,b).degree_list(),e) for q,e in factors],flush=True)
    return f,j,D,E,R


def determinant_data():
    f,j,D,E,P=initial()
    X,Y=S.symbols('X Y')
    # All coefficients use the central scale; k is now the prefix node c.
    Xrel=S.cancel((D.subs(t,X)-D.subs(t,Y))/(X-Y))
    ac=Y**3*(6*Y**2-15*Y*k+10*k*k)
    q=t*(t-k)*(t-k/2)*(t-Y)
    l=S.integrate(S.integrate(q,t),t)
    def cols(h):
        cc=S.Poly(h,t)
        v=cc.eval(X)/X
        # Add any multiple of the first functional, including a constant correction.
        sy=S.cancel((cc.eval(Y)-cc.eval(X))/(Y-X))
        sc=S.cancel((cc.eval(k)-cc.eval(X))/(k-X))
        return S.cancel(v),k**5*sy-ac*sc
    p,r=cols(f);a,s=cols(l)
    V=S.Poly(p*s-a*r,X,Y,k,b,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()
    Xrel=S.Poly(Xrel,X,Y,k,b,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()
    Ds=S.Poly(D.subs(t,Y),X,Y,k,b,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()
    W,=[g for g,e in S.factor_list(P)[1] if S.degree(g,k)==21]
    return W,Ds,Xrel,V

def projection_bound(W,D,T,V):
    """Newton weights of the three successive Sylvester determinants."""
    X,Y=S.symbols('X Y')
    powers=[S.Poly(poly,X,Y,k,b).monoms() for poly in (D,T,V,W)]
    def weight(index,weights):
        return max(sum(i*w for i,w in zip(term,weights)) for term in powers[index])
    def inner(cw,bw,yw):
        return min(4*weight(1,(xw,yw,cw,bw))+2*weight(2,(xw,yw,cw,bw))-8*xw
                   for xw in range(-5,6))
    ymax=inner(0,0,1)
    def outer(cw,bw):
        # Allow every true Y degree between zero and the upper bound.
        return min(max(0,ymax*(weight(0,(0,yw,cw,bw))-3*yw))+3*inner(cw,bw,yw)
                   for yw in range(-5,6))
    cmax,slant=outer(1,0),outer(-1,1)
    assert (ymax,cmax,slant,weight(3,(0,0,-1,1)),S.degree(W,k))==(18,228,30,0,21)
    print('[X] Sylvester weight bounds: inner Y degree',ymax,'outer c degree',cmax,
          'outer b-minus-c weight',slant,'final b degree at most',21*(slant+cmax),flush=True)


def finite_projection():
    W,Ds,Xrel,V=determinant_data()
    projection_bound(W,Ds,Xrel,V)
    X,Y=S.symbols('X Y');p=1009
    assert multiplicity_bounds(W,Ds,Xrel,V,(X,Y,k,b))==2810
    finite=False;control=False
    # For the one-equation deletion also retain the stage-7 equation E(Y).
    f=sum(v*t**i for i,v in enumerate(shape(1,5,b)))
    e0=S.cancel((k**5*f-t**3*(6*t*t-15*t*k+10*k*k)*f.subs(t,k))/(t*k*(t-k)))
    polyE=S.Poly(e0,t).primitive()[1].as_expr().subs(t,Y)
    for B in range(2,30):
        w=S.Poly(W.subs(b,B),k,modulus=p)
        for h,e in w.factor_list()[1]:
            if h.degree()!=1:continue
            C=-int(h.nth(0))*pow(int(h.nth(1)),-1,p)%p
            if not C:continue
            at={b:B,k:C}
            d=S.Poly(Ds.subs(at),Y,modulus=p)
            A=S.Poly(Xrel.subs(at),X,Y,modulus=p)
            M=S.Poly(V.subs(at),X,Y,modulus=p)
            if (d.degree(),A.degree(X),M.degree(X))!=(3,2,4):continue
            g=A.resultant(M)
            # d has full degree: a specialization drop of the second degree
            # only multiplies the fixed-degree resultant by a nonzero power
            # of the leading coefficient of d.
            if not g or d.gcd(g).degree():continue
            if not finite:print('[X] primitive degree-(21,21) curve cannot divide second condition:',
                  'modulus, shape, opening node',p,B,C,'first resultant zero,',
                  'gcd of second resultant with cubic is 1',flush=True)
            finite=True
            e=S.Poly(polyE.subs(at),Y,modulus=p)
            for yy,ey in d.gcd(e).factor_list()[1]:
                if yy.degree()!=1:continue
                Y0=-int(yy.nth(0))*pow(int(yy.nth(1)),-1,p)%p
                if Y0 in (0,C):continue
                div=S.Poly(Xrel.subs({**at,Y:Y0}),X,modulus=p)
                for xx,ex in div.factor_list()[1]:
                    if xx.degree()!=1:continue
                    X0=-int(xx.nth(0))*pow(int(xx.nth(1)),-1,p)%p
                    assert int(V.subs({**at,Y:Y0,X:X0}))%p
                    print('[M] omit the single stage-nine determinant: b,c,Y,X',B,C,Y0,X0,
                          'satisfy P21, D, E, divided cubic',flush=True)
                    control=True;break
                if control:break
            if finite and control:
                data='\n'.join(str(p0).replace('**','^') for p0 in (W,Ds,Xrel,V))+'\n'
                print(subprocess.run([os.environ['MOD_PROJECTION']],input=data,text=True,capture_output=True,
                                     check=True,timeout=75).stdout,end='',flush=True)
                return
    raise AssertionError('no specialization or deletion witness')
if __name__=='__main__':finite_projection()
