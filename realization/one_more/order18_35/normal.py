"""normal.py NAME P [msolve] [drop=K] [sat=1]: the systems X1, X2, X3 of NOTES.md, Section 7, in a normal form with equations of low degree.  P = 0: over Q.
N = J nu = t^2+n3 t^3+..+n8 t^8 (nu of order 1), G = t^2-s t+g.  No inverse of any quantity is used unless sat=1 is given.
X1: nu = nu_c, r = be*q (be = b/c, q = J^3 v0, r = r4 t^4+..+r8 t^8):  t N'-2N = r+(t-c)r'   and   be N' = G r'''-mu r'.   h = N.
X2, X3: b = 0, r = om*q:                                               t N'-2N = r          and   om N' = G r'''-ka r'.   h = N (X2), h = (t-c)N' (X3).
Coefficient of t^j:  (j-2) n_j = (j+1)(r_j-c r_(j+1))  [X2, X3: (j-2) n_j = r_j];   f n_j = ((j-1)(j-2)-m) r_j-s (j+1)(j-1) r_(j+1)+g (j+2)(j+1) r_(j+2),  f = be or om, m = mu or ka.
(REC) for h with M_k = int_0^1 h (1-t)^k dt:  k(k-1)(M_k-e1 M_(k-1)+e2 M_(k-2)) = et M_k, k = 3..9.
X3: M_k = d L_k-L_(k+1), L_k = int nu (1-t)^k, d = 1-c.  New unknowns f1 = e1+d, f2 = e2+d e1, f3 = d e2, e3 = d et make (REC) quadratic.
deg=D (8, 7, 6, 5): the case r_D != 0, r_j = 0 for j > D.  The two equations for j = D then give m = (D-1)(D-2)-f n_D/r_D, which is inserted; r_D != 0 itself is not imposed.
Degenerate solutions r = 0 (N = t^2, v0 = 0) satisfy all equations.  sat=1 adds w r_4 = 1 (always true, q_4 != 0 and be, om != 0)."""
import sys
from sympy import symbols, expand, Poly, Rational, S, factorial
s, g, c, d, f, m, e1, e2, et, f1, f2, f3, e3, w = symbols('s g c d f m e1 e2 et f1 f2 f3 e3 w'); R = symbols('r4:9'); NN = symbols('n3:9')
name, P = sys.argv[1], int(sys.argv[2]); opt = dict(x.split('=') for x in sys.argv[3:] if '=' in x); kind = name[1]
r = lambda j: R[j-4] if 4 <= j <= 8 else S(0); B = lambda i, k: Rational(factorial(i)*factorial(k), factorial(i+k+1)); eq = []
if kind == '1':
    n = {1: S(0), 2: S(1)}; n.update({j: NN[j-3] for j in range(3, 9)}); eq += [(j-2)*n[j]-(j+1)*(r(j)-c*r(j+1)) for j in range(3, 9)]; vs = list(NN)+list(R)+[c]
else: n = {1: S(0), 2: S(1)}; n.update({j: r(j)/S(j-2) for j in range(3, 9)}); vs = list(R)
eq += [f*n[j]-(((j-1)*(j-2)-m)*r(j)-s*(j+1)*(j-1)*r(j+1)+g*(j+2)*(j+1)*r(j+2)) for j in range(2, 9)]
if kind in '12':
    M = [sum(n[i]*B(i, k) for i in n) for k in range(10)]; rec = [k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-et*M[k] for k in range(3, 10)]; vs = [e1, e2, et]+vs
else:
    L = [sum(i*n[i]*B(i-1, k) for i in n) for k in range(11)]
    rec = [k*(k-1)*(L[k+1]-f1*L[k]+f2*L[k-1]-f3*L[k-2])-et*L[k+1]+e3*L[k] for k in range(3, 10)]
    M = [d*L[k]-L[k+1] for k in range(10)]; sub = {f1: e1+d, f2: e2+d*e1, f3: d*e2, e3: d*et}
    assert all(expand(x.subs(sub)+k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-et*M[k]) == 0 for k, x in zip(range(3, 10), rec))
    eq += [f1-e1-d, f2-e2-d*e1, f3-d*e2, e3-d*et]; vs = [f1, f2, f3, e3, e1, e2, et, d]+vs
eq += rec[:7-int(opt.get('drop', 0))]; vs += [s, g, f, m]
if 'deg' in opt:
    D = int(opt['deg']); z = {R[j-4]: S(0) for j in range(D+1, 9)}
    if kind == '1': z.update({NN[j-3]: S(0) for j in range(D+1, 9)})
    z[m] = (D-1)*(D-2)-f*(Rational(D+1, D-2) if kind == '1' else Rational(1, D-2))
    eq = [expand(e.subs(z, simultaneous=True)) for e in eq]; vs = [v for v in vs if v not in z]
if 'sat' in opt: eq.append(w*R[0]-1); vs = [w]+vs
out = []
for e in eq:
    if expand(e) == 0: continue
    p = Poly(expand(e), *vs).clear_denoms()[1].primitive()[1]; assert p.total_degree() <= 2
    if P: p = Poly(p, *vs, modulus=P)
    out.append(''.join(('+' if a > 0 else '-')+str(abs(a))+''.join('*%s^%d' % (v, k) for v, k in zip(vs, mm) if k) for mm, a in p.terms()).lstrip('+'))
if 'msolve' in sys.argv: print(','.join(map(str, vs))+'\n'+str(P)+'\n'+',\n'.join(out))
else: print('ring r=%d,(%s),dp;\noption(redSB);\nideal I=%s;\nint T=timer;\nideal G=slimgb(I);\n"%s characteristic %d: basis",size(G),"dimension",dim(G);\nif (size(G)<40) {G;}\n"r_4^k in the ideal, k ="; int k; for (k=1;k<=6;k++) {if (reduce(r4^k,G)==0) {k; break;}}\n"time",timer-T;\nexit;' % (P, ','.join(map(str, vs)), ',\n'.join(out), ' '.join([name]+sys.argv[3:]), P))
