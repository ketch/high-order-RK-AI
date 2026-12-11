"""Check A of realization/erk_dirk_map/NOTES.md: Zhang's real DIRK (10, 11), own code [N].

Reads D. K. Zhang's exact coefficient file (copied by another agent to
realization/moderate/dirk/data/zhang_dirk10_11.json; read only) with an own loader, evaluates it at 120 digits, and
checks: (1) all rooted trees through order 10 and the order-11 defects; (2) all caterpillar (word) conditions through
order 10; (3) type O at both ends; (4) the profiles d_k (columns) and dh_k (rows, via the reflected tableau);
(5) the opening rows of stages 4 and 5 at both ends: their moments, a fit by a Riemann-Liouville functional I^be_xi,
and Lemma R (xi = c_m + be a_mm), and the two relations rA - a_mm r = alpha r', r(C - c_m) = beta r' used in the proof.

Usage (repository root): python3 realization/checks/erk_dirk_map_a/zhang10_check.py
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[3]
FN = ROOT / "realization/moderate/dirk/data/zhang_dirk10_11.json"
if not FN.exists():  # workstation copy
    FN = Path(__file__).resolve().parent / "zhang_dirk10_11.json"
mp.mp.dps = 120
TOL = mp.mpf(10) ** -80


def q(t):
    return Fraction(int(t[0]), int(t[1]))


def peval(co, x):
    r = mp.mpf(0)
    for c in reversed(co):
        r = r * x + c
    return r


def realroot(co, br):
    lo, hi = mp.mpf(br[0]), mp.mpf(br[1])
    flo, fhi = peval(co, lo), peval(co, hi)
    assert flo * fhi < 0, "no sign change in bracket"
    print("bracket [%s, %s]: values %s, %s" % (br[0], br[1], mp.nstr(flo, 5), mp.nstr(fhi, 5)))
    for _ in range(500):  # bisection: slow but certain
        mid = (lo + hi) / 2
        fm = peval(co, mid)
        if fm == 0:
            return mid
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def load():
    d = json.load(open(FN))
    br = d["real_roots_open_decimal_brackets"]
    k = realroot([mp.mpf(q(t).numerator) / q(t).denominator for t in d["mod_k"]], br["k"])
    ink = lambda a: peval([mp.mpf(q(t).numerator) / q(t).denominator for t in a], k)
    r8 = realroot([ink(a) for a in d["mod_r8"]], br["r8"])
    in8 = lambda a: peval([ink(t) for t in a], r8)
    r9 = realroot([in8(a) for a in d["mod_r9"]], br["r9"])
    val = lambda a: peval([in8(t) for t in a], r9)
    s = len(d["weights"])
    A = mp.matrix(s, s)
    for i, row in enumerate(d["matrix_lower_triangular"]):
        for j, a in enumerate(row):
            A[i, j] = val(a)
    b = [val(a) for a in d["weights"]]
    nodes = [val(a) for a in d["nodes"]]
    return A, b, nodes


def trees(n):
    """Rooted trees with n vertices as sorted tuples of children."""
    T = {1: [()]}
    for m in range(2, n + 1):
        out = set()

        def gen(rem, maxt, acc):
            if rem == 0:
                out.add(tuple(sorted(acc)))
                return
            for size in range(1, rem + 1):
                for t in T[size]:
                    if maxt is None or (size, t) <= maxt:
                        gen(rem - size, (size, t), acc + [(size, t)])

        gen(m - 1, None, [])
        T[m] = [tuple(x[1] for x in sorted(o)) for o in out]
        T[m] = sorted(set(T[m]))
    return T


def size(t):
    return 1 + sum(size(c) for c in t)


def main():
    A, b, nodes = load()
    s = A.rows
    c = [sum(A[i, j] for j in range(s)) for i in range(s)]
    print("s =", s)
    print("max |c - nodes from file| =", mp.nstr(max(abs(c[i] - nodes[i]) for i in range(s)), 3))
    print("strictly upper part zero:", all(A[i, j] == 0 for i in range(s) for j in range(i + 1, s)))
    print("c   ", [mp.nstr(x, 8) for x in c])
    print("diag", [mp.nstr(A[i, i], 8) for i in range(s)])
    impl = [i + 1 for i in range(s) if abs(A[i, i]) > TOL]
    print("implicit stages (a_ii != 0):", impl)
    print("type O start: a_11 =", A[0, 0], " c_1 =", c[0], " row 1 zero:", all(A[0, j] == 0 for j in range(s)))
    print("type O end: column s zero:", all(A[i, s - 1] == 0 for i in range(s)), " c_s - 1 =", mp.nstr(c[s - 1] - 1, 3))
    print("b:", [mp.nstr(x, 6) for x in b])

    # (1) all rooted trees through order 11
    T = trees(11)
    memo = {}

    def g(t):  # stage vector of tree t (product over children of A g(child))
        if t in memo:
            return memo[t]
        v = [mp.mpf(1)] * s
        for ch in t:
            gc = g(ch)
            Ag = [sum(A[i, j] * gc[j] for j in range(i + 1)) for i in range(s)]
            v = [v[i] * Ag[i] for i in range(s)]
        memo[t] = v
        return v

    def gamma(t):
        r = size(t)
        for ch in t:
            r *= gamma(ch)
        return r

    tot = 0
    for n in range(1, 12):
        worst = 0
        for t in T[n]:
            v = g(t)
            phi = sum(b[i] * v[i] for i in range(s))
            worst = max(worst, abs(phi - mp.mpf(1) / gamma(t)))
        tot += len(T[n]) if n <= 10 else 0
        print("order %2d: %4d trees, largest defect %s" % (n, len(T[n]), mp.nstr(worst, 3)))
    print("trees through order 10:", tot)

    # (2) caterpillar conditions through order 10 (words of length <= 9): b w 1 = int_0^1 w(J,t)1
    worst = 0
    cols = {"": ([mp.mpf(1)] * s, {0: Fraction(1)})}
    frontier = [""]
    for L in range(1, 10):
        nf = []
        for w in frontier:
            v, f = cols[w]
            Av = [sum(A[i, j] * v[j] for j in range(i + 1)) for i in range(s)]
            cols["A" + w] = (Av, {k + 1: x / (k + 1) for k, x in f.items()})
            cols["C" + w] = ([c[i] * v[i] for i in range(s)], {k + 1: x for k, x in f.items()})
            nf += ["A" + w, "C" + w]
        frontier = nf
    for w, (v, f) in cols.items():
        exact = sum(x / (k + 1) for k, x in f.items())
        val = sum(b[i] * v[i] for i in range(s))
        worst = max(worst, abs(val - mp.mpf(exact.numerator) / exact.denominator))
    print("caterpillar conditions, %d words of length <= 9: largest defect %s" % (len(cols), mp.nstr(worst, 3)))

    # (4) profiles: F_k = span of residual columns w1 - Q_w(C)1, |w| <= k
    def residual_cols(Am, cm, kmax):
        res = {k: [] for k in range(kmax + 1)}
        for w, (v, f) in cols_of(Am, cm, kmax).items():
            Qv = [sum(mp.mpf(x.numerator) / x.denominator * cm[i] ** k for k, x in f.items()) for i in range(s)]
            res[len(w)].append([v[i] - Qv[i] for i in range(s)])
        return res

    def cols_of(Am, cm, kmax):
        out = {"": ([mp.mpf(1)] * s, {0: Fraction(1)})}
        fr = [""]
        for L in range(1, kmax + 1):
            nf = []
            for w in fr:
                v, f = out[w]
                Av = [sum(Am[i, j] * v[j] for j in range(s)) for i in range(s)]
                out["A" + w] = (Av, {k + 1: x / (k + 1) for k, x in f.items()})
                out["C" + w] = ([cm[i] * v[i] for i in range(s)], {k + 1: x for k, x in f.items()})
                nf += ["A" + w, "C" + w]
            fr = nf
        return out

    def rank_info(vecs):
        if not vecs:
            return 0, None, None
        G = mp.matrix(s, s)
        for v in vecs:
            for i in range(s):
                for j in range(s):
                    G[i, j] += v[i] * v[j]
        ev = sorted([abs(x) for x in mp.eigsy(G)[0]], reverse=True)
        # absolute threshold: entries of the word columns are O(1)..O(10), the evaluation error about 1e-115
        r = sum(1 for x in ev if x > mp.mpf(10) ** -80)
        acc = ev[r - 1] if r > 0 else None
        rej = ev[r] if r < s else None
        return r, acc, rej

    def profile(Am, cm, kmax, label):
        res = residual_cols(Am, cm, kmax)
        acc_vecs, out = [], []
        for k in range(kmax + 1):
            acc_vecs += res[k]
            r, a, rj = rank_info(acc_vecs)
            out.append(r)
            print("  %s k=%d d_k=%d  smallest accepted / largest rejected eigenvalue of Gram (absolute): %s / %s"
                  % (label, k, r, mp.nstr(a, 3) if a is not None else "-", mp.nstr(rj, 3) if rj is not None else "-"))
        return out, res

    print("(4) profiles")
    d, resL = profile(A, c, 9, "left ")
    # reflection: At = Pi A^T Pi, Ct = I - Pi C Pi (needs D(1): bA = b(I-C), checked below), eta~ = Pi b^T
    # For the reflected *columns* we need the start vector eta~ = Pi b^T instead of 1; use rows directly:
    # rows b w with row polynomials; residual rows = b u - b P_u(C).
    Pb = [b[s - 1 - i] for i in range(s)]
    bA = [sum(b[i] * A[i, j] for i in range(s)) for j in range(s)]
    print("D(1) check max|bA - b(I-C)| =", mp.nstr(max(abs(bA[j] - b[j] * (1 - c[j])) for j in range(s)), 3))
    # row polynomials: start 1, A -> J*, C -> t ; residual row = b u - b P_u(C)
    rows = {"": (list(b), {0: Fraction(1)})}
    fr = [""]
    resR = {0: []}
    for L in range(1, 10):
        nf = []
        resR[L] = []
        for u in fr:
            v, P = rows[u]
            vA = [sum(v[i] * A[i, j] for i in range(s)) for j in range(s)]
            # J*P(t) = int_t^1 P = sum x (1 - t^(k+1))/(k+1)
            JP = {}
            for k, x in P.items():
                JP[0] = JP.get(0, 0) + x / (k + 1)
                JP[k + 1] = JP.get(k + 1, 0) - x / (k + 1)
            rows[u + "A"] = (vA, JP)
            rows[u + "C"] = ([v[j] * c[j] for j in range(s)], {k + 1: x for k, x in P.items()})
            nf += [u + "A", u + "C"]
        for u in nf:
            v, P = rows[u]
            bP = [b[j] * sum(mp.mpf(x.numerator) / x.denominator * c[j] ** k for k, x in P.items()) for j in range(s)]
            resR[L].append([v[j] - bP[j] for j in range(s)])
        fr = nf
    acc, dh = [], []
    for k in range(10):
        acc += resR[k]
        r, a, rj = rank_info(acc)
        dh.append(r)
        print("  right k=%d dh_k=%d  accepted/rejected: %s / %s" % (k, r, mp.nstr(a, 3) if a is not None else "-",
                                                                     mp.nstr(rj, 3) if rj is not None else "-"))
    print("d  =", d)
    print("dh =", dh)

    # (5) opening rows at the left end
    def nullrow(vecs, support):
        """Rows supported on `support` (0-based stage indices) orthogonal to all vecs: basis via SVD."""
        M = mp.matrix(len(vecs), len(support))
        for a, v in enumerate(vecs):
            for bb, i in enumerate(support):
                M[a, bb] = v[i]
        U, S, V = mp.svd_r(M)
        Sl = [S[i] for i in range(min(M.rows, M.cols))]
        top = max(Sl)
        null = [V.rows - 1 - t for t in range(V.rows) if t < V.rows and (V.rows - 1 - t >= len(Sl) or Sl[V.rows - 1 - t] < top * mp.mpf(10) ** -60)]
        out = []
        for t in null:
            r = [mp.mpf(0)] * s
            for bb, i in enumerate(support):
                r[i] = V[t, bb]
            out.append(r)
        return out, Sl

    def Fk(res, k):
        out = []
        for j in range(k + 1):
            out += res[j]
        return out

    def analyse_end(Am, cm, res, label):
        print("(5) opening rows,", label)
        rr = {}
        for m, k in ((3, 3), (4, 4), (5, 5)):  # stage m (1-based) row on stages 2..m orthogonal to F_k
            null, Sl = nullrow(Fk(res, k), list(range(1, m)))
            print("  stage %d, rows on stages 2..%d orthogonal to F_%d: dimension %d (smallest sv %s)"
                  % (m, m, k, len(null), mp.nstr(min(Sl), 3)))
            if len(null) != 1:
                continue
            r = null[0]
            rr[m] = (r, k)
            mom = [sum(r[i] * cm[i] ** j for i in range(s)) for j in range(k + 1)]
            # fit (xi, be) from mom_(j+1)(j+1+be) = xi (j+1) mom_j, j = 1, 2 (two equations), check the rest
            j1, j2 = 1, 2
            M = mp.matrix([[mom[j1 + 1], -(j1 + 1) * mom[j1]], [mom[j2 + 1], -(j2 + 1) * mom[j2]]])
            rhs = mp.matrix([-(j1 + 1) * mom[j1 + 1], -(j2 + 1) * mom[j2 + 1]])
            be, xi = mp.lu_solve(M, rhs)
            chk = [abs(mom[j + 1] * (j + 1 + be) - xi * (j + 1) * mom[j]) / abs(mom[j + 1]) for j in range(1, k)]
            amm, cmm = Am[m - 1, m - 1], cm[m - 1]
            print("    be = %s, xi = %s, ratio checks %s; c_m + be a_mm - xi = %s"
                  % (mp.nstr(be, 10), mp.nstr(xi, 10), [mp.nstr(x, 2) for x in chk], mp.nstr(cmm + be * amm - xi, 3)))
            rr[m] = (r, k, be, xi)
        # relations of the proof: r5 A - a55 r5 and r5 (C - c5) restricted to stages 2..n, proportional to r4?
        if 5 in rr and 4 in rr:
            r5, r4 = rr[5][0], rr[4][0]
            r5A = [sum(r5[i] * Am[i, j] for i in range(s)) for j in range(s)]
            x1 = [r5A[j] - Am[4, 4] * r5[j] for j in range(s)]
            x2 = [r5[j] * (cm[j] - cm[4]) for j in range(s)]
            for name, x in (("r5 A - a55 r5", x1), ("r5 (C - c5)", x2)):
                # restrict to H (stages 2..s); proportional to r4 ?
                lam = x[3] / r4[3]
                dev = max(abs(x[j] - lam * r4[j]) for j in range(1, s))
                print("    %s = %s * r4 on stages 2..s, deviation %s" % (name, mp.nstr(lam, 8), mp.nstr(dev, 3)))
        return rr

    analyse_end(A, c, resL, "left end")
    # right end: reflected tableau with start vector eta~ = Pi b^T; columns of the reflection = rows of the original
    At = mp.matrix(s, s)
    for i in range(s):
        for j in range(s):
            At[i, j] = A[s - 1 - j, s - 1 - i]
    ct = [1 - c[s - 1 - i] for i in range(s)]
    resRefl = {k: [[v[s - 1 - i] for i in range(s)] for v in resR[k]] for k in resR}
    print("reflected: At c-check (At eta = Ct eta with eta = Pi b):",
          mp.nstr(max(abs(sum(At[i, j] * Pb[j] for j in range(s)) - ct[i] * Pb[i]) for i in range(s)), 3))
    # Rows of the reflected tableau act on columns P(Ct) eta~; moments use eta~: mom_j = sum r_i ct_i^j eta~_i
    print("(5') right end: moments with the start vector eta~ = Pi b^T")

    def analyse_refl():
        out = {}
        for m, k in ((4, 4), (5, 5)):
            null, Sl = nullrow(Fk(resRefl, k), list(range(1, m)))
            print("  reflected stage %d (original stage %d): null dimension %d" % (m, s + 1 - m, len(null)))
            if len(null) != 1:
                continue
            r = null[0]
            mom = [sum(r[i] * ct[i] ** j * Pb[i] for i in range(s)) for j in range(k + 1)]
            M = mp.matrix([[mom[2], -2 * mom[1]], [mom[3], -3 * mom[2]]])
            rhs = mp.matrix([-2 * mom[2], -3 * mom[3]])
            be, xi = mp.lu_solve(M, rhs)
            chk = [abs(mom[j + 1] * (j + 1 + be) - xi * (j + 1) * mom[j]) / abs(mom[j + 1]) for j in range(1, k)]
            amm = At[m - 1, m - 1]
            print("    be = %s, xi = %s, ratio checks %s; ct_m + be at_mm - xi = %s"
                  % (mp.nstr(be, 10), mp.nstr(xi, 10), [mp.nstr(x, 2) for x in chk], mp.nstr(ct[m - 1] + be * amm - xi, 3)))
            out[m] = (be, xi)
        return out

    analyse_refl()


if __name__ == "__main__":
    main()
