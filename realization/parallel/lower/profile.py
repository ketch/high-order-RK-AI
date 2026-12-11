"""Level profiles of the column and row spaces of an explicit RK method with a grading (schedule).
Computes modulo the prime Q = 2^61-1 [M]. For each k (2k <= p):
  dim E_k, d_k = dim F_k, and for each level j: dim(E_k cap V_j), dim(F_k cap V_j), g_k(j) = dim A_j(k)
  (V_j = columns vanishing on levels < j), and the row analogues (rows supported on levels <= m).
Usage: imported (profile(A, b, grade, p)) or run for midpoint extrapolation: python3 profile.py p"""
import sys
from fractions import Fraction as F
Q = (1 << 61) - 1

def modq(x):
    x = F(x)
    return x.numerator % Q * pow(x.denominator % Q, Q - 2, Q) % Q

def rank(vecs):
    """rank of a list of vectors mod Q (row echelon by pivot dict)."""
    piv = {}
    r = 0
    for v in vecs:
        v = list(v)
        for i in range(len(v)):
            if v[i] == 0: continue
            if i in piv:
                pv = piv[i]; f = v[i]
                v = [(a - f * b) % Q for a, b in zip(v, pv)]
            else:
                inv = pow(v[i], Q - 2, Q)
                piv[i] = [a * inv % Q for a in v]
                r += 1
                break
    return r

def matvec(A, v):
    s = len(v)
    return [sum(A[i][j] * v[j] for j in range(i)) % Q for i in range(s)]

def profile(A, b, grade, p, kmax=None, rows=True):
    s = len(b)
    A = [[modq(x) for x in r] for r in A]; b = [modq(x) for x in b]
    c = [sum(r) % Q for r in A]
    one = [1] * s
    depth = max(grade) + 1
    kmax = kmax if kmax is not None else p // 2
    # columns: words of length L
    cols = {0: [one]}
    for L in range(1, kmax + 1):
        cols[L] = [w for v in cols[L - 1] for w in (matvec(A, v), [ci * vi % Q for ci, vi in zip(c, v)])]
    def Ccol(v, j):
        for _ in range(j): v = [ci * vi % Q for ci, vi in zip(c, v)]
        return v
    # mu_j 1 = A c^{j-1} - c^j / j
    mu = {j: [(x - y * pow(j, Q - 2, Q)) % Q for x, y in zip(matvec(A, Ccol(one, j - 1)), Ccol(one, j))] for j in range(2, kmax + 1)}
    Fw = {}  # F columns with total length exactly L
    for L in range(2, kmax + 1):
        lst = [mu[L]]
        if L - 1 >= 2:
            for v in Fw[L - 1]:
                lst.append(matvec(A, v)); lst.append([ci * vi % Q for ci, vi in zip(c, v)])
        Fw[L] = lst
    out = {}
    lev = grade
    def capdim(vecs, j):  # dim(span cap V_j)
        tot = rank(vecs)
        if j == 0: return tot
        return tot - rank([[v[i] for i in range(s) if lev[i] < j] for v in vecs])
    for k in range(1, kmax + 1):
        E = [v for L in range(k + 1) for v in cols[L]]
        Fl = [v for L in range(2, k + 1) for v in Fw[L]]
        Ed = [capdim(E, j) for j in range(depth + 1)]
        Fd = [capdim(Fl, j) if Fl else 0 for j in range(depth + 1)]
        out[k] = (Ed, Fd)
    return out, depth

def show(out, depth, n):
    print("levels:", list(range(depth)), " n_j:", n)
    for k, (Ed, Fd) in out.items():
        g = [e - f for e, f in zip(Ed, Fd)]
        epiv = [Ed[j] - Ed[j + 1] for j in range(depth)]
        fpiv = [Fd[j] - Fd[j + 1] for j in range(depth)]
        print(f"k={k}: dimE={Ed[0]} d_k={Fd[0]}  g_k(j)={g}")
        print(f"      E-pivots/level={epiv}  F-pivots/level={fpiv}")

if __name__ == "__main__":
    sys.path.insert(0, '../../checks/literature_a')
    from check_midpoint_extrap import midpoint_extrap2, schedule
    p = int(sys.argv[1])
    A, b, chains = midpoint_extrap2(p)
    P = p // 4 + 1
    table = schedule(chains, P, p - 1)
    s = len(b)
    grade = [0] * s
    for row in table:
        for q, t in enumerate(row):
            if t is not None: grade[t] = q + 1
    n = [grade.count(j) for j in range(max(grade) + 1)]
    out, depth = profile(A, b, grade, p)
    show(out, depth, n)

def check_lemmaA(out, depth, p):
    """Lemma A of NOTES.md: for a schedule in D = depth steps and linear order p, dim A_j(k) <= max(0, 2k + (D-p) - j)
    for j >= 1 with j - 1 - k - (D - p) >= -1 (rows with >= D-j letters A exist). Returns the list of violations."""
    bad = []
    for k, (Ed, Fd) in out.items():
        for j in range(1, depth + 1):
            r = j - 1 - k - (depth - p)
            if r < -1: continue
            g = Ed[j] - Fd[j]
            if g > max(0, 2 * k + (depth - p) - j): bad.append((k, j, g))
    return bad
