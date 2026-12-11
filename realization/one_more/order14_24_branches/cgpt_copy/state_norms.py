"""Necessary stage-nine moments at an F4 end opposite an A1 endpoint."""
import math,itertools as it
import sympy as S
from endpoint_opening import curve,b,k,coefficients,middle_row
from implicit import independent_relations

def pr(e):return S.Poly(e,k,b,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()
def equations(m,state):
    f=coefficients(m)
    n=middle_row(f,0,2)
    n.append(sum(v*S.Rational(math.factorial(i)*720,math.factorial(i+9)) for i,v in enumerate(f) if v))
    a,b1,c,d=[v/(j*(j-1)) for j,v in enumerate(n[2:],3)]
    if state=='Ia':return [pr(x) for x in (a*c-b1*b1,a*d-b1*c,b1*d-c*c)]
    R,B,K=S.polys.rings.ring('b,k',S.QQ)
    N=[R.from_expr(v) for v in n[1:]]
    return [pr(sum(aa*math.prod(q**j for q,j in zip(N,e)) for e,aa in form.items()).as_expr())
            for form in independent_relations(state,4)]

def check(m,state):
    P=curve(m)
    g=None; norms=[]
    for eq in equations(m,state):
        # Plain integer polynomial resultant, with constant leading k-coefficient of P.
        norm=S.Poly(S.resultant(P,eq,k),b,domain=S.QQ)
        norms.append(norm)
        g=norm.monic() if g is None else g.gcd(norm)
    fac=S.factor_list(g.as_expr())[1]
    print('  right',state,'F4 left order',m,'shape norm gcd factors',[(q,n) for q,n in fac],flush=True)
    allowed={-5,-4,-3,-2,-1,0,1,2}
    for q,e in fac:
        if S.rem(coefficients(m)[5],q,b)==0:continue
        if S.degree(q,b)==1 and S.solve(q,b)[0] in allowed:continue
        raise AssertionError((m,state,q))
    # Inspect the first two residual norm equations after removing the
    # identified boundary factors. They suffice or can be supplemented
    # by the third geometric minor.
    reduced=[]
    for norm in norms:
        for q,e in fac:
            h=S.Poly(q,b,domain=S.QQ)
            while norm.rem(h).is_zero:norm=norm.exquo(h)
        reduced.append(norm)
    for i in range(len(reduced)):
        others=[v for j,v in enumerate(reduced) if i!=j]
        a=others[0]
        for h in others[1:]:a=a.gcd(h)
        if a.degree()>0:
            print('[X] deleting residual equation',i,'leaves a root of degree at most',a.degree(),flush=True)
            break
    else:
        # Retain a coprime pair if a third row was unnecessary.
        u,v=next((u,v) for u,v in it.combinations(reduced,2) if u.gcd(v).degree()==0 and u.degree()>0)
        print('[X] retained two coprime residual norms: omitting the second leaves degree',u.degree(),flush=True)
    return [q for q,n in fac]
if __name__=='__main__':
    for m,state in it.product((1,2),('Ia','Ib','IIa')):check(m,state)
