"""Checker b: extra checks on the method files.
1. Full (all-tree) effective order of the linear-only ('cat') files.
2. Structure claims of NOTES Section 4 for the (8,10), (9,12) and (9,13) methods.
3. c_s and the D(1) defect of the (6,6) methods."""
import glob
import os
import mpmath as mp
import eob

mp.mp.dps = 60
D = '../../effective_order/methods/'


def eff_order(A, b, pmax, cat=False):
    alpha = eob.rk_char(A, b, pmax)
    beta, res = eob.eff_residuals(alpha, pmax, cat)
    q = 0
    for n in range(1, pmax + 1):
        if max(abs(v * eob.gamma(t)) for (t, v) in res[n]) < mp.mpf(10) ** -35:
            q = n
        else:
            break
    return q


print("1. full effective order of the linear-only files")
for f in sorted(glob.glob(D + '*cat*')):
    A, b, _ = eob.read_method(f, 60)
    print("  %-38s full eff. order %d" % (os.path.basename(f), eff_order(A, b, 9)))


def mv(A, x):
    return [mp.fsum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]


print("2. structure of the (8,10), (9,12), (9,13) methods (stage numbers from 1)")
for f in sorted(glob.glob(D + 's10_p8*') + glob.glob(D + 's12_p9_eff_p9s12G*') + glob.glob(D + 's13_p9*')):
    A, b, _ = eob.read_method(f, 60)
    s = len(b)
    c = [mp.fsum(r) for r in A]
    Ac = mv(A, c)
    Ac2 = mv(A, [x ** 2 for x in c])
    C2 = [abs(Ac[i] - c[i] ** 2 / 2) for i in range(s)]
    C3 = [abs(Ac2[i] - c[i] ** 3 / 3) for i in range(s)]
    q = [Ac[i] - c[i] ** 2 / 2 for i in range(s)]
    Aq = mv(A, q)
    tol = mp.mpf(10) ** -40
    first_C = min(k for k in range(s) if all(C2[i] < tol and C3[i] < tol for i in range(k, s)))
    zb = [i + 1 for i in range(s) if abs(b[i]) < tol]
    nzq = [i + 1 for i in range(s) if abs(q[i]) > tol]
    Aq0 = min(k for k in range(s) if all(abs(Aq[i]) < tol for i in range(k, s)))
    print("  %-36s zero b at stages %s; C(2),C(3) hold for stages >= %d; q nonzero at %s; Aq = 0 for stages >= %d"
          % (os.path.basename(f), zb, first_C + 1, nzq, Aq0 + 1))
    print("     c =", [mp.nstr(x, 5) for x in c])

print("3. (6,6) methods: c_6 and D(1) defect")
for f in sorted(glob.glob(D + 's6_p6*')):
    A, b, _ = eob.read_method(f, 60)
    s = len(b)
    c = [mp.fsum(r) for r in A]
    d = [mp.fsum(b[i] * A[i][j] for i in range(s)) + b[j] * c[j] - b[j] for j in range(s)]
    print("  %-26s c_6 = %s   max|d| = %s   d = %s" % (os.path.basename(f), mp.nstr(c[-1], 6),
          mp.nstr(max(abs(x) for x in d), 4), [mp.nstr(x, 3) for x in d]))
