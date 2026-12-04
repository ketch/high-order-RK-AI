"""Structure report at a refined 19-stage point (certifier, 2026-12-04).

Notation: s = 19 stages, c = A 1 (nodes), C = diag(c).
  q_k = A c^(k-1) - c^k / k            (C-defect column vectors, k >= 1; q_k(i) = 0 for k <= stage order of i)
  d_n = (b o c^n)^T A - b o (1 - c^(n+1))/(n+1)   (D-defect row vectors, n >= 0; Stepanov's d_n)
A number is reported as zero if |x| < tol (default 1e-25; the points have residual ~1e-22..1e-33).
Usage: python3 structure.py <point file in rkjit layout> [tol]
"""
import sys
import mpmath as mp

mp.mp.dps = 70
S = 19


def load(path):
    vals = [mp.mpf(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
    assert len(vals) == S * (S - 1) // 2 + S, len(vals)
    A = [[mp.mpf(0)] * S for _ in range(S)]
    k = 0
    for i in range(S):
        for j in range(i):
            A[i][j] = vals[k]
            k += 1
    b = vals[k:]
    return A, b


def main():
    path = sys.argv[1]
    tol = mp.mpf(sys.argv[2]) if len(sys.argv) > 2 else mp.mpf("1e-25")
    A, b = load(path)
    c = [sum(r) for r in A]
    z = lambda x: abs(x) < tol
    print("c =", [mp.nstr(x, 8) for x in c])
    print("b zero at", [i + 1 for i in range(S) if z(b[i])])
    # node clusters
    cl = {}
    for i in range(S):
        for j in range(i):
            if z(c[i] - c[j]):
                cl.setdefault(j + 1, [j + 1]).append(i + 1)
    print("equal nodes:", cl)
    print("zero a_ij:", [(i + 1, j + 1) for i in range(S) for j in range(i) if z(A[i][j])])
    # stage order per row
    so = []
    for i in range(S):
        k = 1
        while k <= 12 and z(sum(A[i][j] * c[j] ** (k - 1) for j in range(S)) - c[i] ** k / k):
            k += 1
        so.append(k - 1)
    print("stage order per row:", so)
    # D-defects per column
    for n in range(0, 8):
        d = [sum(b[i] * c[i] ** n * A[i][j] for i in range(S)) - b[j] * (1 - c[j] ** (n + 1)) / (n + 1)
             for j in range(S)]
        nz = [j + 1 for j in range(S) if not z(d[j])]
        print(f"d_{n} nonzero at columns", nz)
        # cluster sums of d_n
        sums = {r: mp.nstr(sum(d[m - 1] for m in mem), 3) for r, mem in cl.items()}
        print(f"   cluster sums of d_{n}:", sums)


if __name__ == "__main__":
    main()
