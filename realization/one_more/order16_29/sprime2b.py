"""Equation (E) for the state II beta: N = w_y f(y)+w_k f(k)+w_1 f(1), nodes 0, y, k, 1 different.
(E) says: sum over xi of w_xi [(xi-la) f'(xi) + (1-n1) f(xi)] = 0 for f = t^2..t^6. The only relation between these six functionals is the
divided difference of f/t^2 over y,y,k,k,1,1 (case tau != 0), or all coefficients vanish (tau = 0, treated in NOTES.md)."""
from sympy import symbols, factor, factor_list, resultant, together, fraction, expand, integrate, Rational as R, Poly, gcd, groebner, rem
t,y,k,r=symbols('t y k r')
om=expand(t*(t-y)*(t-k)*(t-1)); o1=om.diff(t); o2=o1.diff(t); nodes=(y,k,1)
# (xi-la) om''(xi) = (n1-1) om'(xi): determinant of the rows (xi om'', om'', om')
from sympy import Matrix
M=Matrix([[x*o2.subs(t,x),o2.subs(t,x),o1.subs(t,x)] for x in nodes])
E1=factor(M.det()); print('E1',E1)
aa=k**3*(6*k**2-15*k+10)
# kernel vector (1,-la,-(n1-1)) from the rows xi = k, 1 ; weights w_xi = 1/(om'(xi)^2 (xi-la)) up to a common factor (A_xi/xi^2 = 1/om'(xi)^2)
r1,r2=M.row(1),M.row(2); c=r1.cross(r2); la=together(-c[1]/c[0]); print('la =',factor(la))
w=lambda x:1/(o1.subs(t,x)**2*(x-la))
E2=factor(fraction(together(w(k)*aa*(k-y)+w(1)*(1-y)))[0]); print('E2',E2)
q=expand(t*(t-1)*(t-R(1,2))*(t-k)); J2=integrate(expand(integrate(q.subs(t,r),(r,0,t)).subs(t,r)),(r,0,t))
E3=factor(fraction(together(sum(w(x)*J2.subs(t,x) for x in nodes)))[0]); print('E3',E3)
bad={y,y-1,k,k-1,y-k,k-y}
fs=lambda E:[f for f,_ in factor_list(E)[1] if f not in bad]
for f1 in fs(E1):
    for f2 in fs(E2):
        for f3 in fs(E3):
            G=groebner([f1,f2,f3,expand(symbols('D')*y*(y-1)*k*(k-1)*(y-k)-1)],symbols('D'),y,k,order='grevlex')
            print('common zeros of',f1,'|',f2,'|',f3,':','none' if G.exprs==[1] else [factor(g) for g in groebner([e for e in G.exprs],symbols('D'),y,k,order='lex').exprs if symbols('D') not in g.free_symbols],flush=True)
print('tau = 0, N = f(k): needs a = 0 and J^2q(k) = 0; resultant of',factor(J2.subs(t,k)),'and 6k^2-15k+10:',resultant(6*k**2-15*k+10,factor_list(J2.subs(t,k))[1][-1][0],k))
print('y = 1/2: N_8(q) = 0 there if c_8 = y and N_8 is the second functional (value at y, modulo f(k), f(1)): q(1/2) = 0')
