# Lemma used in NOTES Section 5: F -> F(y_i), F'(y_i), i = 1,2,3, are independent on t^2 P_5 (degree <= 7) for distinct nonzero y_i
from sympy import symbols, Matrix, factor, prod
y=symbols('y1:4'); M=Matrix([[v**(k+2) for k in range(6)] for v in y]+[[(k+2)*v**(k+1) for k in range(6)] for v in y]); print(factor(M.det()))
