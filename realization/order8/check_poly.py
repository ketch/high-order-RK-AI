"""Step 5 of PROOF.md by direct computation (the proof does not need it).  For each weight index m and each pair of types (om, g), build om and g from the
moment conditions and evaluate <om g>, <om Jg>.  Exact arithmetic in Q[c]/(Q_m(c)) for type (iii).   python3 check_poly.py"""
from sympy import *
t,c,d,m=symbols('t c d m')
I=lambda f: integrate(expand(f),(t,0,1))
J=lambda f: integrate(expand(f),(t,0,t))
def Qm(mm): n=mm+6; return expand(24-36*n*t+12*n*(n+1)*t**2-n*(n+1)*(n+2)*t**3)
def orth(wt,n):
    """the polynomial of degree <= n orthogonal to 1..t^(n-1) for wt; asserts that it is unique"""
    N=Matrix(n,n+1,lambda i,j:I(wt*t**(i+j))).nullspace(); assert len(N)==1; return expand(sum(N[0][j]*t**j for j in range(n+1)))
def quo_root(Q,x): return expand(quo(Poly(Q,t),Poly(t-x,t),domain=QQ[x]).as_expr())      # Q/(t-x) modulo Q(x)
for mm in range(0,7):
    Q=Qm(mm); assert all(I(Q*t*(1-t)**(mm+1)*t**j)==0 for j in range(3)) and Q.subs(t,0)!=0 and Q.subs(t,1)!=0
    kap={'i':orth(t**3*(1-t)**(mm+1),2),'ii':orth(t**2*(1-t)**(mm+1),2),'iii':quo_root(Q,c)}
    lam={'i':orth(t*(1-t)**(mm+3),2),'ii':orth(t*(1-t)**(mm+2),2),'iii':quo_root(Q,d)}
    out=[]
    for a,k in kap.items():
        for b,l in lam.items():
            om,g=(1-t)**(mm+1)*k,t*l; e1,e2=expand(I(om*g)),expand(I(om*J(g)))
            gens=[c,d]; ideal=[Q.subs(t,c),Q.subs(t,d)]
            G=groebner([e1,e2]+ideal,c,d,order='lex',domain=QQ); G2=groebner([e2]+ideal,c,d,order='lex',domain=QQ)
            assert G.exprs==[1]; out.append(f"({a},{b}'): <om Jg> alone {'excludes' if G2.exprs==[1] else 'does not exclude'}")
    print(f'm={mm}: no pair (om,g) with <om g> = <om Jg> = 0.',out if mm==0 else '',flush=True)
# the last step for all m: c and c/2 cannot both be roots of Q_m
n=m+6; q=lambda x:24-36*n*x+12*n*(n+1)*x**2-n*(n+1)*(n+2)*x**3
R=factor(resultant(Poly(q(c),c),Poly(expand(8*q(c/2)),c))); print('Res_c(Q_m(c), 8 Q_m(c/2)) =',R)
B=17*m**3-5*m**2-680*m-1600; assert rem(R,B,m)==0 and all(R.subs(m,i)!=0 for i in range(50)); assert all(B.subs(m,i)%17 for i in range(17)); print('17m^3-5m^2-680m-1600 has no zero modulo 17')
