"""Check A: opening rows (stages 3, 4, 5 at both ends) of a stored tableau, own code [N].

For stage m (k = m at the DIRK left end with type O, k = m - 1 for explicit methods; given on the command line as
the shift), the row on stages 2..m orthogonal to F_k; its moments mom_j = r P(C) eta for P = t^j are fitted by a
Riemann-Liouville functional I^be_xi (two ratios), the other ratios are checked, and Lemma R (xi = c_m + be a_mm) is
evaluated. Right end: reflected tableau (Pi A^T Pi, I - Pi C Pi, start vector Pi b^T), as in short_proofs.tex.

Usage (repository root): python3 realization/checks/erk_dirk_map_a/rows_check.py FILE SHIFT
  SHIFT = 0 for DIRK (row of stage m orthogonal to F_m), 1 for explicit (orthogonal to F_(m-1)).
"""
import sys
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 90


def load(fn):
    ent, bb, n = {}, {}, 0
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith("#"):
            continue
        if t[0] == "a":
            i, j = int(t[1]), int(t[2]); ent[(i, j)] = mp.mpf(t[3]); n = max(n, i)
        elif t[0] == "b":
            bb[int(t[1])] = mp.mpf(t[2]); n = max(n, int(t[1]))
    A = mp.matrix(n, n)
    for (i, j), v in ent.items():
        A[i - 1, j - 1] = v
    return A, [bb.get(i + 1, mp.mpf(0)) for i in range(n)]


def residual_cols(A, c, eta, kmax):
    s = A.rows
    out = {0: []}
    cols = {"": (list(eta), {0: Fraction(1)})}
    fr = [""]
    for L in range(1, kmax + 1):
        nf, out[L] = [], []
        for w in fr:
            v, f = cols[w]
            cols["A" + w] = ([sum(A[i, j] * v[j] for j in range(s)) for i in range(s)], {k + 1: x / (k + 1) for k, x in f.items()})
            cols["C" + w] = ([c[i] * v[i] for i in range(s)], {k + 1: x for k, x in f.items()})
            nf += ["A" + w, "C" + w]
        for w in nf:
            v, f = cols[w]
            Q = [sum(mp.mpf(x.numerator) / x.denominator * c[i] ** k for k, x in f.items()) * eta[i] for i in range(s)]
            out[L].append([v[i] - Q[i] for i in range(s)])
        fr = nf
    return out


def nullrows(vecs, support, s):
    M = mp.matrix(len(vecs), len(support))
    for a, v in enumerate(vecs):
        for b, i in enumerate(support):
            M[a, b] = v[i]
    U, S, V = mp.svd_r(M)
    sv = [S[i] for i in range(min(M.rows, M.cols))] + [mp.mpf(0)] * max(0, M.cols - M.rows)
    idx = [t for t in range(M.cols) if sv[t] < mp.mpf(10) ** -40]
    return [[V[t, support.index(i)] if i in support else mp.mpf(0) for i in range(s)] for t in idx], sv


def analyse(A, c, eta, shift, label):
    s = A.rows
    res = residual_cols(A, c, eta, 6)
    print(label)
    for m in (3, 4, 5):
        k = m - shift
        F = [v for L in range(k + 1) for v in res[L]]
        null, sv = nullrows(F, list(range(1, m)), s)
        if len(null) != 1:
            print("  stage %d: %d rows on stages 2..%d orthogonal to F_%d; skipped" % (m, len(null), m, k)); continue
        r = null[0]
        mom = [sum(r[i] * c[i] ** j * eta[i] for i in range(s)) for j in range(k + 1)]
        if k < 3:
            print("  stage %d: k = %d, too few moments" % (m, k)); continue
        Mx = mp.matrix([[mom[2], -2 * mom[1]], [mom[3], -3 * mom[2]]])
        be, xi = mp.lu_solve(Mx, mp.matrix([-2 * mom[2], -3 * mom[3]]))
        chk = [mp.nstr(abs(mom[j + 1] * (j + 1 + be) - xi * (j + 1) * mom[j]) / abs(mom[j + 1]), 2) for j in range(1, k)]
        print("  stage %d (k=%d): c_m = %s, a_mm = %s, be = %s, xi = %s, ratio checks %s, c_m + be a_mm - xi = %s"
              % (m, k, mp.nstr(c[m - 1], 8), mp.nstr(A[m - 1, m - 1], 6), mp.nstr(be, 8), mp.nstr(xi, 10), chk,
                 mp.nstr(c[m - 1] + be * A[m - 1, m - 1] - xi, 3)))


def main():
    fn, shift = sys.argv[1], int(sys.argv[2])
    A, b = load(fn)
    s = A.rows
    c = [sum(A[i, j] for j in range(s)) for i in range(s)]
    analyse(A, c, [mp.mpf(1)] * s, shift, "%s: left end" % fn)
    At = mp.matrix(s, s)
    for i in range(s):
        for j in range(s):
            At[i, j] = A[s - 1 - j, s - 1 - i]
    ct = [1 - c[s - 1 - i] for i in range(s)]
    eta = [b[s - 1 - i] for i in range(s)]
    print("  reflected: max |At eta - Ct eta| =", mp.nstr(max(abs(sum(At[i, j] * eta[j] for j in range(s)) - ct[i] * eta[i]) for i in range(s)), 3))
    analyse(At, ct, eta, shift, "%s: right end (reflected stage m = stage %d+1-m)" % (fn, s))


if __name__ == "__main__":
    main()
