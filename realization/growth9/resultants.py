"""resultants.py [X]: det of q, tq, t^2q, Jq, tJq, J^2q on V_6, and the resultant of I_2(q), I_3(q), for both openings."""
import sympy as sp
t,k,x=sp.symbols('t k x'); J=lambda f: sum(c*t**(m[0]+1)/(m[0]+1) for m,c in sp.Poly(sp.expand(f),t).terms())
for nm,q,o in (('I',t**2*(t-1)**2,4),('II',t*(t-1)*(2*t-1)*(t-k),3)):
    q=sp.expand(q); L=[q,t*q,t**2*q,J(q),t*J(q),J(J(q))]; M=sp.Matrix([[sp.Poly(sp.expand(f),t).coeff_monomial(t**i) for i in range(1,7)] for f in L])
    print(nm,'det:',sp.factor(M.det()),' resultant:',sp.factor(sp.resultant(sp.cancel(J(J(q))/t**o),sp.cancel(J(J(J(q)))/t**(o+1)),t)))
