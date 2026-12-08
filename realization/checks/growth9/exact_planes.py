"""exact_planes.py   Exact computation over Q for the check of growth9 (own code; sympy).
Part 1: planes V = <z1',z2'> in V_5 with t z1' = a z1 - g z2, (t-x) z2' = -g' z1, degree of JV equal to 6, a = 2..5, x != 0,
        that contain Jq (or (t-h)q) and are killed by N_7.  The plane is built from its defining equations, not from a formula."""
from sympy import *
t,x,h,k,d,s,al,be,w=symbols('t x h k d s al be w')
J=lambda f:integrate(expand(f),(t,0,t))
def co(f,n): P=Poly(expand(f),t); return [P.coeff_monomial(t**i) for i in range(1,n+1)]
qI=expand(t**2*(t-1)**2); qII=expand(t*(t-1)*(t-Rational(1,2))*(t-k))
# a (opening II): N_7 = f(k) - a f(1) and N_7(Jq) = 0
JqII=J(qII); aII=factor(JqII.subs(t,k)/JqII.subs(t,1))
print('opening II: N_7 = f(k) - a f(1), a =',aII,'  int_0^1 q =',factor(JqII.subs(t,1)))
def NI(f): return diff(f,t).subs(t,1)+d*diff(f,t).subs(t,0)
def NII(f): return f.subs(t,k)*JqII.subs(t,1)-f.subs(t,1)*JqII.subs(t,k)
def family(a):
    """z2 = t^(a+1)+..., degree 6, z1 = -(t-x) z2'/g', with g' = 1: t z1' - a z1 + g z2 = 0, g determined"""
    cs=symbols('u%d:7'%(a+1)); G=symbols('G')
    z2=sum(c*t**(a+1+i) for i,c in enumerate(cs)); z1=expand(-(t-x)*diff(z2,t)); E=Poly(expand(t*diff(z1,t)-a*z1+G*z2),t)
    # leading coefficient: G = 6(6-a); then solve downward from u6 = 1
    sol={cs[-1]:Integer(1),G:Integer(6*(6-a))}
    for i in range(len(cs)-2,-1,-1):
        eq=E.coeff_monomial(t**(a+1+i)).subs(sol); r=solve(eq,cs[i]); assert len(r)==1; sol[cs[i]]=r[0]
    assert all(expand(c.subs(sol))==0 for c in E.all_coeffs()),a
    z1=expand(z1.subs(sol)); z2=expand(z2.subs(sol)); V=[expand(diff(z1,t)),expand(diff(z2,t))]
    M=Matrix([co(f,6) for f in V+[t*V[0],t*V[1],z1,z2]]); print('family a = %d: z2 ='%a,factor(z2),'  dim Q_1(V) =',M.rank()); assert M.rank()<=4
    return V
print('\nPart 1')
fam={a:family(a) for a in range(2,6)}
def minors3(V,f):
    M=Matrix([co(V[0],5),co(V[1],5),co(f,5)]); from itertools import combinations
    return [m for m in (expand(M[:,list(c)].det()) for c in combinations(range(5),3)) if m!=0]
for op,q,N,par in (('I',qI,NI,[d]),('II',qII,NII,[k])):
    for a,V in fam.items():
        for name,f,ex in (('Jq',J(q),[]),('(t-h)q',expand((t-h)*q),[h])):
            mem=minors3(V,f); van=[expand(N(v)) for v in V]
            side=[w*x-1] if op=='I' else [w*x*k*(k-1)-1]
            gens=[w]+ex+[x]+([k] if op=='II' else [])
            G0=groebner(mem+side,*gens,order='grevlex',domain=QQ)
            fin=(G0.exprs!=[1])
            G1=groebner(mem+van+side,*( [w]+ex+par+[x] ),order='grevlex',domain=QQ)
            print('opening %-2s a=%d  %-7s in V: %s;  and N_7 V = 0: %s'%(op,a,name,'solutions exist' if fin else 'no solution','NO SOLUTION' if G1.exprs==[1] else 'SOLUTIONS '+str(G1.exprs)),flush=True)
