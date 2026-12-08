# seeds: row s_3 with (j+1-th) x_{j+1} = xi x_j, J_1 (integral over [0,1]) as the row s_4; condition on t P_3; then x from s_3((t(t-1)(t-x))^2)' = 0
from sympy import *
th,xi,x,X=symbols('th xi x X')
# x_j multiplied by (2-th)(3-th)(4-th)(5-th)
den=[j+1-th for j in range(1,5)]
m=[prod(den[j:])*xi**j for j in range(5)]          # m[j-1] ~ x_j, common factor
M=Matrix(4,4,lambda i,k:[Rational(1,factorial(i+3)),Rational(1,factorial(i+2)),m[i],m[i+1]][k])
d=factor(M.det()); print('curve:',d)
u=Poly(expand(diff((X*(X-1)*(X-x))**2,X)),X)
q=sum(u.coeff_monomial(X**j)*factorial(j)*m[j-1] for j in range(1,6))
print('s_3(u):',factor(q))
