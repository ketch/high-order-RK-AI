"""systems.py NAME FORMAT P : writes one of the polynomial systems of NOTES.md, Section 7.
FORMAT = msolve (P = prime) or singular (P = 0 or a prime).  sympy, exact.
Family (R3): q = J^3 v0 = t^4+q5 t^5+..+q8 t^8, G = t^2-s t+g, t G q'''-2G q''+(de t+ep) q'+ze q = 0.
h: a polynomial in V_8.  M_k = int_0^1 h (1-t)^k dt.  (REC) k(k-1)(M_k-e1 M_(k-1)+e2 M_(k-2)) = et M_k, k = 3..9 (e1 = x'+y', e2 = x'y', et = eta').
X1: h = J(G v0-mu u0), 3 mu = 4+ka+ze, b != 0.   X2: b = 0, h = J nu.   X3: b = 0, h = (t-c) nu.   nu = G v0-ka u0, u0 = q', ka = 4-de, b = 2s+ep.
Always g != 0 and s^2 != 4g (inverses w1, w2).  X2, X3 also use x' != y' (e1^2 != 4 e2).
Controls: C1 = X1 without the last two equations of (REC); C2, C3 the same for X2, X3; D1 = X1 without b != 0."""
import sys
from sympy import symbols, expand, diff, integrate, Poly, Rational, beta, S
t = symbols('t'); q5, q6, q7, q8, s, g, de, ep, ze, e1, e2, et, c, w1, w2, w3 = symbols('q5 q6 q7 q8 s g de ep ze e1 e2 et c w1 w2 w3')
name, fmt, P = sys.argv[1], sys.argv[2], int(sys.argv[3])
q = t**4+q5*t**5+q6*t**6+q7*t**7+q8*t**8; G = t**2-s*t+g; J = lambda f: integrate(expand(f), t)
R3 = Poly(expand(t*G*diff(q, t, 3)-2*G*diff(q, t, 2)+(de*t+ep)*diff(q, t)+ze*q), t).all_coeffs(); R3 = [r for r in R3 if r != 0]; assert len(R3) == 6
ka, b = 4-de, 2*s+ep; v0, u0 = diff(q, t, 3), diff(q, t); kind = name[1]
if kind == '1': h = J(G*v0-(4+ka+ze)/S(3)*u0)
else: nu = expand(G*v0-ka*u0); h = J(nu) if kind == '2' else expand((t-c)*nu)
hp = Poly(h, t); assert hp.degree() <= 8 and hp.eval(0) == 0
M = [sum(a*Rational(1, 1)*beta(i+1, k+1).rewrite('gamma').simplify() for (i,), a in hp.terms()) for k in range(10)]
rec = [k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-et*M[k] for k in range(3, 10)]
if name[0] == 'C': rec = rec[:-2]
eq = R3+rec+[w1*g-1, w2*(s**2-4*g)-1]; vs = [w1, w2]
if kind == '1':
    if name[0] != 'D': eq.append(w3*b-1); vs.append(w3)
else: eq += [b, w3*(e1**2-4*e2)-1]; vs.append(w3)
vs += [e1, e2, et]+([c] if kind == '3' else [])+[q5, q6, q7, q8, s, g, de, ze]
eq = [expand(e.subs(ep, -5*g*q5)) for e in eq]; eq = [e for e in eq if e != 0]            # the coefficient of t^3 of (R3): ep = -5 g q5
out = []
for e in eq:
    p = Poly(e, *vs).clear_denoms()[1].primitive()[1]
    if P: p = Poly(p, *vs, modulus=P)
    st = ''.join(('+' if a > 0 else '-')+str(abs(a))+''.join('*%s^%d' % (v, k) for v, k in zip(vs, m) if k) for m, a in p.terms()).lstrip('+')
    assert '(' not in st and '/' not in st; out.append(st)
V = ','.join(map(str, vs))
if fmt == 'msolve': print(V+'\n'+str(P)+'\n'+',\n'.join(out))
else: print('ring r=%d,(%s),dp;\noption(redSB);\nideal I=%s;\nint T=timer;\nideal S=slimgb(I);\n"%s characteristic %d: basis",size(S),"dimension",dim(S),"S[1]=",S[1];\n"time",timer-T;\nexit;' % (P, V, ',\n'.join(out), name, P))
