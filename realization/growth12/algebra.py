"""algebra.py: two checks of Section 5 of NOTES.md.
(1) [X] rows as vectors over Q(x,y,z,...): the linear equations of steps 5.4 to 5.6 are solved again by sympy.
(2) [M] the last special case (5.5) built from functionals modulo P = 23, without any formula of 5.5: f1 from the recurrence (5.1), h1, f2, g3 from the definitions, nu by
    linear algebra; then dim Q_2(nu), dim Q_3(nu), the relation a(t)nu+b(t)J nu+... = 0 and the roots of a are computed and compared with {0, x, y}."""
import random, sys
from sympy import symbols, Matrix, solve, factor, simplify, zeros
x, y, z, x2, et, zz = symbols('x y z x2 et zz')                                   # y = node y2; zz = node of stage 19
N = ['h1', 'f2', 'f1', 'g3', 'g2', 'g1', 'l2', 'l1']; E = {n: Matrix([[int(m == n) for m in N]]) for n in N}; h1, f2, f1, g3, g2, g1, l2, l1 = (E[n] for n in N)
A = {'h1': f1, 'f2': (x - z)*f1 + g2, 'f1': g1, 'g2': l2, 'g1': l1}; C = {'h1': z*h1 + f1 + f2, 'f2': x2*f2 + g3, 'f1': x*f1 + g2, 'g2': y*g2 + et*l1}
def ap(M, r): 
    assert all(r[i] == 0 or n in M for i, n in enumerate(N)); return sum((r[i]*M[n] for i, n in enumerate(N) if r[i] != 0), zeros(1, 8))
assert simplify(ap(C, A['h1']) + ap(A, A['h1']) - ap(A, C['h1'])) == zeros(1, 8)                        # h1Z = 0
A['g3'] = (ap(C, A['f2']) + ap(A, A['f2']) - x2*A['f2']).applyfunc(factor)                                # from f2Z = 0
print('g3A =', dict(zip(N, A['g3'])))
e = symbols('e_f2 e_f1 e_g3 e_g2 e_g1'); ev = sum((c*r for c, r in zip(e, (f2, f1, g3, g2, g1))), zeros(1, 8))
s = solve(list(ap(A, ev) - f1), e, dict=True); assert len(s) == 1; s = {k: factor(v) for k, v in s[0].items()}; print('eA = f1:', s); ev = ev.subs(s)
be, al, m1, m2 = symbols('be al m1 m2'); L = h1 + be*f2 + al*f1; m = m2*f2 + m1*f1                         # h2A = L, h2(C-zz) = m
eq = ap(C, L) - zz*L + ap(A, L) - ap(A, m) - (z - zz)*(h1 - ev); t = solve(list(eq)[2:6], [be, al, m1, m2], dict=True); assert len(t) == 1; t = t[0]
cond = factor(simplify(eq.subs(t)[1])); print('h2: remaining equation:', cond, '| be =', factor(t[be]), '| al =', factor(t[al]), '| m2 =', factor(t[m2]))
for v in (x, y): assert simplify(cond.subs(zz, v)) == 0; print('h3 with the node of h2 =', v, ': m2+be+1/(zz-z) =', factor(simplify((t[m2] + t[be] + 1/(zz - z)).subs(zz, v))), '(must be 0)')
# (2)
P = 23; inv = lambda a: pow(a % P, P - 2, P); rng = random.Random(1)
def null(M, n):
    M = [list(r) for r in M]; piv = []; r = 0
    for c in range(n):
        i = next((i for i in range(r, len(M)) if M[i][c] % P), None)
        if i is None: continue
        M[r], M[i] = M[i], M[r]; k = inv(M[r][c]); M[r] = [a*k % P for a in M[r]]
        for j in range(len(M)):
            if j != r and M[j][c]: f = M[j][c]; M[j] = [(a - f*b) % P for a, b in zip(M[j], M[r])]
        piv.append(c); r += 1
    out = []
    for c in range(n):
        if c not in piv:
            v = [0]*n; v[c] = 1
            for i, p in enumerate(piv): v[p] = -M[i][c] % P
            out.append(v)
    return out
rank = lambda M: len(M[0]) - len(null(M, len(M[0])))
S = lambda f: [f[n + 1]*inv(n + 2) % P for n in range(len(f) - 1)]                                        # index n is the value at t^(n+1)
T = lambda f, c: [(f[n + 1] - c*f[n]) % P for n in range(len(f) - 1)]
Jp = lambda v: [0] + [v[i]*inv(i + 2) % P for i in range(len(v) - 1)]; tp = lambda v: [0] + v[:-1]
good = cases = 0; from collections import Counter; res = Counter()
for test in range(1200):
    X, Y, X2, ETA = rng.sample(range(1, P), 4); f = [rng.randrange(1, P), rng.randrange(1, P)]
    for n in range(1, 8):                                                                                  # f1((t-X)(t-Y)w) = ETA f1(J^2 w), w = t^n
        d = (1 - ETA*inv((n + 1)*(n + 2))) % P
        if not d: break
        f.append(((X + Y)*f[n] - X*Y*f[n - 1])*inv(d) % P)
    if len(f) < 9: continue
    a = [(n + 2)*f[n] % P for n in range(9)]; G1, G2 = S(f), T(f, X)                                        # a: h1 at t^2..t^10
    for Z in range(1, P):
        if Z in (X, Y, X2): continue
        for F1 in range(P):
            H = [F1] + a; F2 = [(p - q) % P for p, q in zip(T(H, Z), S(H))]; G3 = T(F2, X2)
            if rank([r[:8] for r in (f, F2, G1, G2, G3)]) < 5 or rank([r[:8] for r in (f, F2, G1, G2, G3, H)]) > 5: continue
            cases += 1; nu = null([r[:7] for r in (f, F2, G1, G2, G3, S(G1), S(G2))], 7)
            if len(nu) != 1: continue
            v = nu[0] + [0]*3; w = [v, tp(v), tp(tp(v)), tp(tp(tp(v)))]; j = Jp(v); w += [j, tp(j), tp(tp(j))]; k = Jp(j); w += [k, tp(k), Jp(k)]
            q2 = rank([w[i] for i in (0, 1, 2, 4, 5, 7)]); rel = null([list(r) for r in zip(*w)], 10); good += 1; kills = all(sum(p*q for p, q in zip(H, u)) % P == 0 for u in w)
            r = rel[0]; A_ = lambda c: (r[0] + r[1]*c + r[2]*c*c + r[3]*c**3) % P; B_ = lambda c: (r[4] + r[5]*c + r[6]*c*c) % P
            res[('h1 kills Q_3(nu):', kills, ' dim Q_2, Q_3 =', q2, 10 - len(rel), ' roots of a are 0, x, y:', A_(0) == A_(X) == A_(Y) == 0 and r[3] != 0, ' b at x, y not 0:', B_(X) != 0 != B_(Y), ' nu of order 1:', v[0] != 0)] += 1
print('functionals with h1 in <f1,f2,g1,g2,g3> on V_8:', cases, ' of these with nu != 0:', good)
for k, n in res.items(): print('  %d cases:' % n, *k)
