"""Invariants used to place an explicit tableau in Zhang's ERK12 width-19 case tree.

usage: python3 erk_invariants.py FILE [GMAX=10] [DIGITS=130]

Definitions (Zhang's, as in external/RKResearch/ai-generated/research/erk12-nineteen-aligned-five-seven-terminal-alias-ranks):
grade = tree size - 1; E_g = span{Phi(t): grade(t) <= g}; F_g = pure part = {Phi(alpha): model(alpha) = 0}, where the
model of a tree t is the polynomial (|t|/gamma(t)) X^(|t|-1). F_g is spanned by u_t = Phi(t) - (|t|/gamma(t)) c^(|t|-1).
Y = I - C; aligned: bA = bY; one-spill: dim(F_5 + C F_5) = 6 < f_6; full spread: F_6 = F_5 + C F_5.
"""
import sys, time
from fractions import Fraction
from rkcore import read_tableau, trees, FixedPoint, phi_all, Span, check_gap

path = sys.argv[1]
gmax = int(sys.argv[2]) if len(sys.argv) > 2 else 10
D = int(sys.argv[3]) if len(sys.argv) > 3 else 130
t0 = time.time()
s, A, b = read_tableau(path)
fp = FixedPoint(D)
S = fp.S
T, by = trees(gmax + 1)
Phi, APhi, Af = phi_all(fp, A, T, gmax + 1)
c = [sum(row) for row in A]
cf = [fp.fx(x) for x in c]
print('file', path, 'stages', s)

# powers of c in fixed point
cp = [[S] * s]
for k in range(1, gmax + 1):
    cp.append([fp.mul(cp[-1][i], cf[i]) for i in range(s)])

E = Span(fp)
F = Span(fp)
snapE, snapF = {}, {}
dimsE, dimsF = [], []
for g in range(0, gmax + 1):
    n = g + 1
    for k in by[n]:
        ch, sz, gam = T[k]
        if E.dim() < s:
            E.add(Phi[k])
        u = [Phi[k][i] - (cp[g][i] * sz) // gam for i in range(s)] if g > 0 else [0] * s
        if F.dim() < s:
            F.add(u)
    dimsE.append(E.dim())
    dimsF.append(F.dim())
    snapE[g] = [q[:] for q in E.Q]
    snapF[g] = [q[:] for q in F.Q]
check_gap(E, 'E')
check_gap(F, 'F')
print('dim E_g, g=0..%d:' % gmax, dimsE, ' gap (min accepted, max rejected rel. residual):', E.gap())
print('f_g = dim F_g, g=0..%d:' % gmax, dimsF, ' gap:', F.gap())
print('check dim E_g - f_g - (13-g) for g=6..%d:' % gmax, [dimsE[g] - dimsF[g] - (13 - g) for g in range(6, gmax + 1)])

# F_5 + C F_5
sp = Span(fp)
for q in snapF[5]:
    sp.add(q)
for q in snapF[5]:
    sp.add([fp.mul(cf[i], q[i]) for i in range(s)])
check_gap(sp, 'F5+CF5')
print('dim(F_5 + C F_5) =', sp.dim(), ' gap:', sp.gap(), ' f_6 =', dimsF[6])
# C F_5 inside F_6 ?
F6 = Span(fp)
F6.Q = snapF[6]
worst = max(F6.residual([fp.mul(cf[i], q[i]) for i in range(s)])[0] for q in snapF[5])
print('max residual of C F_5 against F_6:', fp.tostr(worst))
# is F_5 + C F_5 = F_6 (full spread)?
print('full spread F_6 = F_5 + C F_5:', sp.dim() == dimsF[6])

# alignment bA = b(I - C), exact arithmetic on the stored decimals
bA = [sum(b[i] * A[i][j] for i in range(s)) for j in range(s)]
diff = [bA[j] - b[j] * (1 - c[j]) for j in range(s)]
print('max |bA - b(I-C)| = %.3e' % float(max(abs(x) for x in diff)))
print('(bA)_%d = %.6g,  b_%d(1-c_%d) = %.6g,  b_%d a_%d,%d = %.6g' % (
    s - 1, float(bA[s - 2]), s - 1, s - 1, float(b[s - 2] * (1 - c[s - 2])), s, s, s - 1, float(b[s - 1] * A[s - 1][s - 2])))
print('c_%d = %.20g   |c_%d - 1| = %.3e' % (s, float(c[s - 1]), s, float(abs(c[s - 1] - 1))))
print('b_%d = %.10g   b_%d - 1/42 = %.6g' % (s, float(b[s - 1]), s, float(b[s - 1] - Fraction(1, 42))))
print('last column of A zero: max |a_i,%d| = %.3e' % (s, float(max(abs(A[i][s - 1]) for i in range(s)))))

# e_s in E_6, and 42 b_s F(c) - e_s in F_6 with F = X D(X), D = 132X^5 - 330X^4 + 300X^3 - 120X^2 + 20X - 1
E6 = Span(fp)
E6.Q = snapE[6]
es = [0] * s
es[s - 1] = S
r, _ = E6.residual(es)
print('relative residual of e_%d against E_6: %s' % (s, fp.tostr(r)))
Dco = [-1, 20, -120, 300, -330, 132]
Fco = [0] + Dco  # F = X*D
bs = fp.fx(b[s - 1])
Fc = [sum(Fco[k] * cp[k][i] for k in range(7)) for i in range(s)]
v = [42 * fp.mul(bs, Fc[i]) - es[i] for i in range(s)]
r2, _ = F6.residual(v)
print('relative residual of 42 b_s F(c) - e_s against F_6: %s  (|v| ~ %s)' % (fp.tostr(r2), fp.tostr(max(abs(x) for x in v))))
# extra facts
zw = [i + 1 for i in range(s) if abs(b[i]) < Fraction(1, 10 ** 50)]
print('zero weights (|b_i| < 1e-50): stages', zw)
rep = [(i + 1, j + 1) for i in range(s) for j in range(i + 1, s) if abs(c[i] - c[j]) < Fraction(1, 10 ** 50)]
print('repeated nodes:', rep)
print('c_4 - 2c_3 = %.3e, c_5 - 2c_3 = %.3e' % (float(c[3] - 2 * c[2]), float(c[4] - 2 * c[2])))
g2 = [sum(A[i][j] * c[j] for j in range(s)) - c[i] ** 2 / 2 for i in range(s)]
print('support of Ac - c^2/2 (|.| > 1e-50):', [i + 1 for i in range(s) if abs(g2[i]) > Fraction(1, 10 ** 50)])
print('time %.1f s' % (time.time() - t0))
