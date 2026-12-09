"""equations17.py                     [X]  compares my equations with those of prove17.py and direct17.py, for Y1, Y0, Y2 and D = 4..7.
equations17.py NAME D PRIME [drop=j]   writes my equations, with f zz = 1, as msolve input.
My equations come from Section 5 of ../../one_more/order17_32/NOTES.md (differential equations, not the formulas for the coefficients):
 N from t N-2 J N = (t-z) w (Y1), J w (Y2); f N = G w''-mu w with mu found by division from the coefficient of t^D; (REC) with M_k from the
 binomial expansion of (1-t)^k.  Y0 is Y1 with z = 0.  u_k is the coefficient w_k of the notes.
The author's programs were READ, not run or imported: `theirs_prove` and `theirs_direct` are typed from the formulas in their source
 (n2 = w1 = w2 = w3 = 1, b = f z)."""
import sys
from math import comb, gcd, lcm, factorial as fa
from sympy import QQ, Matrix
from sympy.polys.rings import ring
R, *V = ring('f,s,g,mu,z,e1,e2,h,u3,u4,u5,u6,u7', QQ); f, s, g, mu, z, e1, e2, h = V[:8]; U = V[8:]; o = R(0)
add = lambda *t: [sum((a*p[k] for a, p in t if k < len(p)), o) for k in range(max(len(p) for _, p in t))]
X = lambda p: [o]+list(p)
I = lambda p: [o]+[p[k]*QQ(1, k+1) for k in range(len(p))]
D1 = lambda p: [k*p[k] for k in range(1, len(p))]
def moments(N): return [sum((N[i]*sum(QQ((-1)**j*comb(k, j), i+j+1) for j in range(k+1)) for i in range(len(N))), o) for k in range(10)]
def rec(N): M = moments(N); return [k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-h*M[k] for k in range(3, 10)]
def reduced(name, D):
    w = [o]*3+U[:D-2]; zz = o if name == 'Y0' else z; rhs = I(w) if name == 'Y2' else add((1, X(w)), (-zz, w))
    N = [o, R(1)]+[rhs[k+1]*QQ(k+1, k-1) for k in range(2, D+1)]; assert not any(add((1, X(N)), (-2, I(N)), (-1, rhs)))
    v = D1(D1(w)); e = add((f, N), (-1, X(X(v))), (s, X(v)), (-g, v), (mu, w)); top = e[D]; q = top.exquo(w[D]); m = mu-q     # q = mu-D(D-1)+a f
    assert not m.coeff(mu) and q.coeff(mu) == 1
    return N, m, [x.compose(mu, m) for x in e[:D] if x], rec(N)
def theirs_direct(name, D):
    w = [o]*3+U[:D-2]; be = lambda a, b: QQ(fa(a)*fa(b), fa(a+b+1)); zz = o if name == 'Y0' else z
    r = I(w) if name == 'Y2' else [a for a in add((-zz, w), (1, X(w)))]; N = [o, R(1)]+[r[k+1]*QQ(k+1, k-1) for k in range(2, D+1)]
    m = D*(D-1)-f*(QQ(1, D-1) if name == 'Y2' else QQ(D+1, D-1)); dd = D1(D1(w))
    eq = add((f, N), (-1, add((g, dd), (-s, X(dd)), (1, X(X(dd))))), (m, w)); assert eq[0] == 0 == eq[D]
    M = [sum((N[j]*be(j, k) for j in range(len(N))), o) for k in range(10)]
    return eq[1:D]+[k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-h*M[k] for k in range(3, 10)]
def theirs_prove(name, D):
    r = lambda k: U[k-3] if 3 <= k <= D else o; S, G, H = 2-e1, 1-e1+e2, h-12; be = lambda a, b: QQ(fa(a)*fa(b), fa(a+b+1)); c = z; b = f*z
    if name == 'Y1':
        N = [o, R(1)]+[QQ(k+1, k-1)*(r(k)-c*r(k+1)) for k in range(2, D+1)]; fN = [o, f]+[QQ(k+1, k-1)*(f*r(k)-b*r(k+1)) for k in range(2, D+1)]
    else:
        N = [o, R(1)]+[QQ(k+1 if name == 'Y0' else 1, k-1)*r(k) for k in range(2, D+1)]; fN = [f*x for x in N]
    a = QQ(1, D-1) if name == 'Y2' else QQ(D+1, D-1); out = []
    for k in range(1, D+1): out.append((k*(k-1)-D*(D-1))*r(k)+a*f*r(k)-(k+1)*k*s*r(k+1)+(k+2)*(k+1)*g*r(k+2)-fN[k])
    assert out.pop() == 0
    H0 = N+[o, o]; W = [(i+2)*(i+1)*(H0[i]-S*H0[i+1]+G*H0[i+2])-(H+12)*H0[i] for i in range(D+1)]; ip = lambda a, b: sum((x*y*be(i+j, 3) for i, x in enumerate(a) for j, y in enumerate(b)), QQ(0)); Q = []
    for j in range(7):                                                                     # monic, orthogonal for (1-t)^3
        q = [QQ(0)]*j+[QQ(1)]
        for p in Q: t = ip([QQ(0)]*j+[QQ(1)], p)/ip(p, p); q = [a_-t*(p[i] if i < len(p) else 0) for i, a_ in enumerate(q)]
        Q.append(q)
    return out+[sum((sum(x*be(i+l, 3) for l, x in enumerate(q))*W[i] for i in range(D+1)), o)+q[0]*G*H0[1] for q in Q]
def rk(ps): ms = sorted({m for p in ps for m in p.keys()}); return Matrix([[p.get(m, 0) for m in ms] for p in ps]).rank()
def clear(p): L = lcm(*[int(c.denominator) for c in p.coeffs()]); p = p*L; return p*QQ(1, gcd(*[int(c) for c in p.coeffs()]))
if len(sys.argv) > 1:
    name, D, P = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); drop = int(dict(a.split('=') for a in sys.argv[4:]).get('drop', 0))
    N, m, E, Rr = reduced(name, D); E = [clear(p) for p in (E+Rr[:7-drop])]; nm = [str(a) for a in R.symbols]; use = [any(k[i] for p in E for k in p.keys()) for i in range(len(nm))]
    tx = lambda p: '+'.join(str(int(c) % P if P else int(c))+''.join('*%s^%d' % (nm[i], a) for i, a in enumerate(k) if a) for k, c in p.terms() if not P or int(c) % P).replace('+-', '-')
    L = [tx(p) for p in E]+['zz*f-1']; assert not any('(' in l for l in L)
    print(','.join(['zz']+[a for a, t in zip(nm, use) if t])); print(P); print(',\n'.join(L)); sys.exit()
for name in ('Y1', 'Y0', 'Y2'):
    for D in range(4, 8):
        N, m, E, Rr = reduced(name, D); A = E+Rr; B = [p for p in theirs_prove(name, D) if p]; C = [p for p in theirs_direct(name, D) if p]
        r = (rk(A), rk(B), rk(C), rk(A+B+C)); assert len(set(r)) == 1
        print(name, 'D =', D, 'ranks: mine, prove17, direct17, all together =', r, ' mu =', m)
