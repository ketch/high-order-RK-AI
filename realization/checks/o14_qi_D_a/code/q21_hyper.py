"""Q21: hyperplane matrix M(w,h) of the A2 central curve (last_pair/README.md, 'A2. The two hyperplane degrees'),
own construction, and exact kernel chains at w = 0 and w = 1 (lower bounds on the order of det M(w,h) for EVERY h).
Row S (4 of the 8 central forms): det [A_S(f); h] = sum_j h_j (-1)^j det(A_S without g-column j), a quartic in f.
M_j(w)[S, monomial] = coefficient.  Each M_j entry is a polynomial of degree <= 4 in w."""
import itertools as it, sys, time, random
from fractions import Fraction as Fr
from central import central_matrix, wadd
from linalg import nullspace, matvec, rref

A = central_matrix()
def wmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out
def det_w(rows):  # rows: list of lists of w-polys
    n = len(rows)
    if n == 1: return rows[0][0]
    tot = [Fr(0)]
    for j in range(n):
        if all(c == 0 for c in rows[0][j]): continue
        sub = [r[:j] + r[j + 1:] for r in rows[1:]]
        d = wmul(rows[0][j], det_w(sub))
        tot = wadd(tot, d if j % 2 == 0 else [-x for x in d])
    return tot

SUBSETS = list(it.combinations(range(8), 4))
MONOS = list(it.combinations_with_replacement(range(5), 4))
MIDX = {m: k for k, m in enumerate(MONOS)}

def build():
    # Mj[j][S][mono] = w-poly
    M = [[[[Fr(0)] for _ in MONOS] for _ in SUBSETS] for _ in range(5)]
    for s, S in enumerate(SUBSETS):
        for jdel in range(5):
            cols = [c for c in range(5) if c != jdel]
            sign = -1 if jdel % 2 else 1
            for idx in it.product(range(5), repeat=4):
                rows = [[A[S[a]][idx[a]][c] for c in cols] for a in range(4)]
                d = det_w(rows)
                if all(x == 0 for x in d): continue
                m = MIDX[tuple(sorted(idx))]
                M[jdel][s][m] = wadd(M[jdel][s][m], [sign * x for x in d])
    return M

def shift(p, w0):  # coefficients of p(w) in powers of (w - w0)
    n = len(p); out = [Fr(0)] * n
    # Taylor: p(w0 + e) = sum_k e^k sum_i C(i,k) p_i w0^(i-k)
    from math import comb
    for k in range(n):
        out[k] = sum(comb(i, k) * p[i] * Fr(w0) ** (i - k) for i in range(k, n))
    return out

def chain(M, w0, log):
    D = 5  # degrees 0..4
    N = [[[[None] * 70 for _ in range(70)] for _ in range(D)] for _ in range(5)]
    for j in range(5):
        for s in range(70):
            for m in range(70):
                sh = shift(M[j][s][m] + [Fr(0)] * (D - len(M[j][s][m])), w0)
                for k in range(D): N[j][k][s][m] = sh[k]
    total = 0; dims = []
    while True:
        stacked = [row for j in range(5) for row in N[j][0]]
        ker = nullspace(stacked, 70)
        if not ker: break
        # verify the kernel against all 350 rows
        for fj, v in ker:
            assert all(x == 0 for x in matvec(stacked, v))
        dims.append(len(ker)); total += len(ker)
        free = [fj for fj, v in ker]
        for j in range(5):
            for k in range(D):
                for s in range(70):
                    row = N[j][k][s]
                    newvals = {fj: sum(row[i] * v[i] for i in range(70) if v[i] != 0) for fj, v in ker}
                    for fj in free: row[fj] = newvals[fj]
            # divide replaced columns by (w - w0): shift coefficient index down
            for s in range(70):
                for fj in free:
                    assert N[j][0][s][fj] == 0
                    for k in range(D - 1): N[j][k][s][fj] = N[j][k + 1][s][fj]
                    N[j][D - 1][s][fj] = Fr(0)
        log(f"  w0={w0}: kernel dimension {len(ker)} (free coordinates {free})")
    return dims, total

if __name__ == '__main__':
    out = open(sys.argv[1], 'w') if len(sys.argv) > 1 else sys.stdout
    def log(s): print(s, file=out, flush=True)
    t = time.time(); M = build(); log(f"built M_j(w), 5 x 70 x 70, in {time.time()-t:.0f} s")
    degs = [max(len(M[j][s][m]) for j in range(5) for m in range(70)) - 1 for s in range(70)]
    log(f"row w-degree bounds (max over entries): sum = {sum(degs)}; per-row max = {max(degs)}")
    # rows with r w-dependent forms: degree <= r
    bound = sum(sum(1 for r in S if r < 5) for S in SUBSETS)
    log(f"sum over rows of the number of w-dependent forms (degree bound for det in w): {bound}")
    for w0 in (0, 1):
        dims, tot = chain(M, w0, log)
        log(f"w0={w0}: chain {tuple(dims)}, total order >= {tot}")
    # positive control / nondegeneracy: det M(2, h) for a random integer h modulo 1009 (and exactly over Q)
    random.seed(1)
    p = 1009
    for trial in range(2):
        h = [random.randint(1, 50) for _ in range(5)]
        Mw = [[sum(h[j] * sum(c * 2 ** k for k, c in enumerate(M[j][s][m])) for j in range(5)) for m in range(70)] for s in range(70)]
        R, piv = rref(Mw, 70)
        log(f"w=2, h={h}: rank over Q = {len(piv)}")
    out.close()
