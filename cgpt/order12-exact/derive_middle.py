"""Derive the first field polynomial from the reflected moments over Q."""
from math import factorial
import sympy as S
from method import P

d,t = S.symbols('d t')
B,C,E = S.symbols('B C E')
def moment(k):
    return sum(v*S.Rational(factorial(j)*factorial(k+1),
                            k*(k+1)*factorial(j+k+3))
               for j,v in enumerate((E,C,B,1),1))

M,r = S.linear_eq_to_matrix([moment(i+1)-d*moment(i) for i in range(2,5)],(B,C,E))
coeff = [S.factor(q) for q in M.inv()*r]
g = S.together(t**3+coeff[0]*t**2+coeff[1]*t+coeff[2]).as_numer_denom()[0]
resultant = S.resultant(g,8*g.subs(t,t/2),t)
factors = S.factor_list(resultant)[1]
assert [(S.degree(f,d),m) for f,m in factors] == [(3,1),(3,1),(12,1)]
big = next(f for f,m in factors if S.degree(f,d)==12)
assert tuple(S.Poly(big,d).all_coeffs()) == P
print('B, C, E =',*coeff,sep='\n')
print('Resultant factors:',[(str(f) if S.degree(f,d)<12 else 'P(d)',m) for f,m in factors])
