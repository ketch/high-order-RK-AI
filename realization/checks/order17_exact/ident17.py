"""Opening of type (9,1), stages 1 to 14: exact tests [X].
(1) sympy, identities in xi, z1, w1 (unit d) used in CHECK.md, Section 4. (2) Rational arithmetic: the hypotheses of Lemma A at the stages 6 to 14, with the formulas of
visible17.py and table17.py rewritten here, at random rational parameters; the kernels are computed, not quoted."""
import random, sympy as S
from fractions import Fraction as F
t, xi, z, w = S.symbols('t xi z w'); J = lambda f: S.integrate(S.expand(f), t); zero = lambda e: S.cancel(S.together(e)) == 0
q = t*(t-1); qq = S.expand(q*S.diff(q, t)); k = xi*(xi-1)*(4*xi-5)/(6*xi**2-15*xi+10); print('(1) JJ((t-k)qq\')(xi) = 0:', zero(J(J((t-k)*qq)).subs(t, xi))); s = S.symbols('s')
print('    a = k^3(6k^2-15k+10):', zero(J(q**2).subs(t, s)/J(q**2).subs(t, 1)-s**3*(6*s**2-15*s+10)))
Q = t**2*(t-xi)**2; p0, p1, p2 = S.symbols('p0:3'); rel = J(Q*(p0+p1*t+p2*t**2)).subs(t, xi); P1 = S.solve(rel, p1)[0]; Pc = p0+P1*t+p2*t**2; e1, e0 = p2/7, -p0/(3*xi); Cu = t*(t-xi)*(e1*t+e0)
print('    J(Q Pc)(xi) = 0 implies J(Q Pc) = Q Cu:', zero(J(Q*Pc)-Q*Cu)); b0, b1 = S.symbols('b0 b1'); Pb = b0+b1*t-e1*t**2; Ph = S.expand(Cu+(t-z)*Pb); print('    Ph has degree 2:', S.Poly(Ph, t).degree() == 2)
print("    (Q Ph)' = Q Pc + Q Pb + (t-z1)(Q Pb)':", zero(S.diff(Q*Ph, t)-Q*Pc-Q*Pb-(t-z)*S.diff(Q*Pb, t)))
Psi = S.Function('Psi')(t); print("    ((t-w1)Psi)' = Psi + (t-w1)Psi', (J Psi-(t-w1)Psi)' = -(t-w1)Psi':", S.simplify(S.diff((t-w)*Psi, t)-Psi-(t-w)*S.diff(Psi, t)) == 0, S.simplify(Psi-S.diff((t-w)*Psi, t)+(t-w)*S.diff(Psi, t)) == 0)
# ---------- (2) ----------
def pmul(f, g):
    r = [F(0)]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] += a*b
    return r
def padd(*T): n = max(len(f) for c, f in T); return [sum((c*f[i] for c, f in T if i < len(f)), F(0)) for i in range(n)]
Ji = lambda f: [F(0)]+[a/(i+1) for i, a in enumerate(f)]; dif = lambda f: [a*i for i, a in enumerate(f)][1:]; ev = lambda f, x: sum((a*x**i for i, a in enumerate(f)), F(0)); lin = lambda x: [-x, F(1)]; ap = lambda nu, f: sum((a*b for a, b in zip(nu, f)), F(0)) if len([a for a in f[len(nu):] if a]) == 0 else 1/0
def rref(M):
    M = [list(r) for r in M]; pv = []; r = 0
    for c in range(len(M[0])):
        i = next((i for i in range(r, len(M)) if M[i][c]), None)
        if i is None: continue
        M[r], M[i] = M[i], M[r]; M[r] = [x/M[r][c] for x in M[r]]
        for l in range(len(M)):
            if l != r and M[l][c]: e = M[l][c]; M[l] = [a-e*b for a, b in zip(M[l], M[r])]
        pv.append(c); r += 1
        if r == len(M): break
    return M[:r], pv
def kernel(M):
    R, pv = rref(M); n = len(M[0]); out = []
    for f in range(n):
        if f in pv: continue
        v = [F(0)]*n; v[f] = F(1)
        for r, p in zip(R, pv): v[p] = -r[f]
        out.append(v)
    return out
def solve(M, v): R, pv = rref([list(r)+[x] for r, x in zip(M, v)]); assert pv == list(range(len(M[0]))); return [r[-1] for r in R]
E = lambda x, n=8: [x**i for i in range(n+1)]; I = lambda x, n=8: [x**(i+1)/(i+1) for i in range(n+1)]; D1 = lambda x, n=8: [F(0)]+[i*x**(i-1) for i in range(1, n+1)]; rnd = random.Random(17); ok = True
for trial in range(6):
    xi_, z1, w1, w3 = (F(rnd.randrange(-900, 1900), rnd.randrange(301, 997)) for _ in range(4)); k_ = xi_*(xi_-1)*(4*xi_-5)/(6*xi_**2-15*xi_+10); a = k_**3*(6*k_**2-15*k_+10); Q_ = pmul([F(0), F(0), F(1)], pmul(lin(xi_), lin(xi_))); n7 = padd((F(1), E(k_)), (-a, E(F(1)))); tm = [[F(0)]*i+Q_ for i in range(3)]
    la = [ap(n7, dif(p)) for p in tm]; mu = [ev(Ji(p), xi_) for p in tm]; pc = [la[(i+1) % 3]*mu[(i+2) % 3]-la[(i+2) % 3]*mu[(i+1) % 3] for i in range(3)]; e1_, e0_ = pc[2]/7, -pc[0]/(3*xi_); cu = [F(0), -e0_*xi_, e0_-e1_*xi_, e1_]; bb = solve([la[:2], la[1:]], [la[2]*e1_, la[1]*e0_*xi_-la[2]*(e0_-e1_*xi_)]); Pb_ = bb+[-e1_]; ph = padd((F(1), cu), (F(1), pmul(lin(z1), Pb_)))[:3]
    ka = -ev(cu, w1)/ev(ph, w1); be = -(ev(dif(cu), w1)+ka*ev(dif(ph), w1))/ev(ph, w1); w2 = -(cu[2]+ka*ph[2]+be*(ph[1]-w1*ph[2]))/(e1_+be*ph[2])-2*w1; psi = pmul(Q_, ph); jp = Ji(psi); n0 = ev(jp, xi_); E2 = padd((F(1), jp), (F(-1), pmul(psi, lin(w1)))); E1 = pmul(pmul(Q_, pmul(lin(w1), lin(w1))), lin(w2)); om = -ev(dif(E2), w2)/ev(dif(E1), w2); ts = [ev(jp, w1)/n0, ev(E2, w2)/n0, ev(padd((F(1), E2), (om, E1)), w3)/n0]
    pad = lambda f: [(f[i] if i < len(f) else F(0)) for i in range(1, 7)]; un = lambda i: [F(int(j == i)) for j in range(1, 7)]; G = [dif(pmul(Q_, p)) for p in (Pb_, ph)]
    ze1 = [F(0)]+solve([pad(Ji(g)) for g in G]+[pad(pmul(lin(z1), g)) for g in G]+[un(1), un(6)], [0, 0, 0, 0, F(1), F(0)]); ze2 = [F(0)]+solve([pad(psi), pad(dif(pmul(psi, lin(w1)))), pad(padd((F(1), dif(pmul(Q_, cu))), (ka, dif(psi))))]+[un(1), un(2), un(6)], [0, 0, 0, F(1), F(0), F(0)])
    st = [(6, 4, k_, padd((F(1), D1(F(1))), ((1-k_)/k_, D1(F(0))))), (7, 5, k_, n7), (8, 5, xi_, I(xi_)), (9, 6, xi_, E(xi_)), (10, 6, z1, ze1), (11, 6, w1, ze2)]+[(12+i, 7, x, padd((F(1), E(x)), (-s_, E(xi_)))) for i, (x, s_) in enumerate(zip((w1, w2, w3), ts))]
    rows = [(99, E(F(0))), (4, E(F(1))), (3, I(F(1)))]; dims = []
    for nm, j, x, nu in st:
        K = kernel([f[:j] for o, f in rows if o >= j-1]); good = all(ap(nu, Ji(f)) == 0 and ap(nu, pmul(lin(x), f)) == 0 for f in K); dims.append(len(K)); ok &= good
        # control: the next node must not work (only where the kernel is not 0)
        if trial == 0: print('(2) stage %d, order %d: kernel dimension %d, hypotheses of Lemma A hold: %s; with the node changed by 1/1000: %s' % (nm, j, len(K), good, all(ap(nu, pmul(lin(x+F(1, 1000)), f)) == 0 for f in K)))
        rows.append((j, nu))
    K7 = kernel([f[:8] for o, f in rows if o >= 7]); same = all(f[0] == 0 and all(ev(f, x) == s_*ev(f, xi_) for x, s_ in zip((w1, w2, w3), ts)) for f in K7); ok &= same and len(K7) == 4; print('    parameters %d: kernel dimensions %s, U_7 after 14: %d, f(0) = 0 and f(W_i) = t_i f(xi) there: %s' % (trial+1, dims, len(K7), same))
print('all exact tests passed:', ok)
