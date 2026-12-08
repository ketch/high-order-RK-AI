"""Equation (E) of NOTES.md: (i+1-n1) N(t^i) = la i N(t^(i-1)), i = 2..6, for the four states of stage 9 (unit c_4 = c_5 = 1).
Exact over Q (sympy Groebner bases). A factor is listed only if it is nonzero in the state; D is its inverse."""
from sympy import symbols, groebner, Rational as R, together, fraction, expand, factor, integrate, factor_list
t,la,n1,k,y,d,z,D=symbols('la0 la n1 k y d z D'); t=symbols('t')
val=lambda x,f:f.subs(t,x); der=lambda x,f:f.diff(t).subs(t,x)
JJ=lambda f:integrate(integrate(f.subs(t,symbols('r')),(symbols('r'),0,t)).expand().subs(t,symbols('r')),(symbols('r'),0,t)).expand()
def run(nm,N,nonzero,gens):
    m=[None]+[together(N(t**i)) for i in range(1,7)]
    eq=[expand(fraction(together((i+1-n1)*m[i]-la*i*m[i-1]))[0]) for i in range(2,7)]
    pr=1
    for f in nonzero: pr*=f
    G=groebner(eq+[expand(D*pr-1)],D,*gens,order='grevlex')
    print(nm,'nonzero factors:',nonzero); print('   basis:','[1]: no solution' if G.exprs==[1] else [factor(g) for g in G.exprs if D not in g.free_symbols],flush=True)
aa=k**3*(6*k**2-15*k+10)
# I alpha: N = f''(1)+d f''(0)+z f'(0), d != 0
run('I alpha',lambda f:f.diff(t,2).subs(t,1)+d*f.diff(t,2).subs(t,0)+z*der(0,f),[d],[la,n1,z,d])
# II alpha: N = f'(k)-a f'(1)+z f'(0); k != 0, 1
run('II alpha, a != 0',lambda f:der(k,f)-aa*der(1,f)+z*der(0,f),[k,k-1,6*k**2-15*k+10],[la,n1,z,k])
# I beta: N = A f(y)+f'(1)-f(1)/(1-y)-d(1-y)/y f'(0), N(J^2 q) = 0, q = t^2(t-1)^2; also the limit N = f(y)
q1=expand(t**2*(t-1)**2); J1=JJ(q1)
N0=lambda f:der(1,f)-val(1,f)/(1-y)-d*(1-y)/y*der(0,f)
print('J^2 q at y, opening I:',factor(val(y,J1)))
run('I beta, J^2q(y) != 0',lambda f:N0(f)*val(y,J1)-N0(J1)*val(y,f),[y,y-1,d,factor_list(val(y,J1))[1][-1][0]],[la,n1,d,y])
# II beta: N = B0 f(y) + B1 (f(k)/(k-y)-a f(1)/(1-y)), N(J^2 q) = 0
q2=expand(t*(t-1)*(t-R(1,2))*(t-k)); J2=JJ(q2)
N1=lambda f:val(k,f)*(1-y)-aa*val(1,f)*(k-y)
print('J^2 q at y, opening II:',factor(val(y,J2)))
run('II beta, y != k, 1',lambda f:expand(val(y,J2)*N1(f)-N1(J2)*val(y,f)),[k,k-1,y,y-1,y-k],[la,n1,y,k])
print('N_8 proportional to ... see NOTES.md for the solutions listed here')
