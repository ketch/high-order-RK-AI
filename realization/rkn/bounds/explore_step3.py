# Exploration: Step 3 of an RKN analog of lem:two (generic case gamma != 0).
import sympy as sp
j,i,th,xi,chi,be,ga = sp.symbols('j i theta xi chi beta gamma')
P1 = th**3*(j+1) - (be*th**2 + ga*(j**2+j-xi*th))*(j-1) + ga*th*xi*(j+1)
P0 = -th**3*chi + xi*(be*th**2 + ga*(j**2+j-xi*th))
rho = lambda J: -P0.subs(j,J)/P1.subs(j,J)
# Riccati: theta*rho_{i+3}*rho_{i+2} = (i+1)*rho_{i+2} - xi
expr = sp.together(th*rho(i+3)*rho(i+2) - (i+1)*rho(i+2) + xi)
num = sp.expand(sp.numer(expr))
coeffs = sp.Poly(num, i).all_coeffs()
print('degree', len(coeffs)-1)
sols = sp.solve(coeffs, [chi,be,ga], dict=True)
print(sols)
zz = sp.symbols('zz')
G = sp.groebner(coeffs + [zz*th*xi*ga - 1], zz, chi, be, ga, th, xi, order='lex')
print(G.exprs)
