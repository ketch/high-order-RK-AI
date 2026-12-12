"""Check B: order conditions of a DIRK tableau file at high precision (own code).

Usage: python3 order_check_b.py FILE s p
Reads lines 'a i j value' and 'b i value' (1-based), requires j <= i (lower triangular incl. diagonal).
For all rooted trees through order p+1 computes res(t) = b.Phi(t) - 1/gamma(t) with mpmath at 120 digits,
reports max |res| per order, structural data (zero rows, nodes, b_1, a_ss, c_s, b_s), and a negative control:
the same check after perturbing b_1 by 1e-20 and a_21 by 1e-20 separately.
"""
import sys
import mpmath as mp
from trees_b import build_trees

mp.mp.dps = 120


def read_tableau(fn, s):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    seenA, seenb = set(), set()
    for line in open(fn):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        w = line.split()
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2])
            if not (1 <= j <= i <= s):
                raise ValueError(f"entry a {i} {j} outside the lower triangle of an {s}-stage DIRK")
            if (i, j) in seenA:
                raise ValueError(f"duplicate a {i} {j}")
            seenA.add((i, j))
            A[i - 1][j - 1] = mp.mpf(w[3])
        elif w[0] == 'b':
            i = int(w[1])
            if not (1 <= i <= s) or i in seenb:
                raise ValueError(f"bad b index {i}")
            seenb.add(i)
            b[i - 1] = mp.mpf(w[2])
        else:
            raise ValueError("unknown line: " + line)
    missing = [(i, j) for i in range(1, s + 1) for j in range(1, i + 1) if (i, j) not in seenA]
    if missing or len(seenb) != s:
        raise ValueError(f"missing entries: {missing}, b given for {sorted(seenb)}")
    return A, b


def residuals(A, b, pmax):
    s = len(b)
    trees, gam, by_order = build_trees(pmax)
    g = []
    u = []  # u(t) = A g(t)
    for (o, ch) in trees:
        v = [mp.mpf(1)] * s
        for c in ch:
            v = [v[i] * u[c][i] for i in range(s)]
        g.append(v)
        u.append([mp.fsum(A[i][j] * v[j] for j in range(i + 1)) for i in range(s)])
    out = {}
    for n in range(1, pmax + 1):
        out[n] = max(abs(mp.fsum(b[i] * g[t][i] for i in range(s)) - mp.mpf(1) / gam[t]) for t in by_order[n])
    # scaled residual gamma*b.Phi - 1 at the top order
    out['scaled_top'] = max(abs(gam[t] * mp.fsum(b[i] * g[t][i] for i in range(s)) - 1) for t in by_order[pmax])
    return out


def report(A, b, p, label):
    r = residuals(A, b, p + 1)
    m_le = max(r[n] for n in range(1, p + 1))
    print(f"[{label}] max |b.Phi - 1/gamma| over orders <= {p}: {mp.nstr(m_le, 3)};  order {p+1}: {mp.nstr(r[p+1], 3)}")
    print("   per order:", ", ".join(f"{n}:{mp.nstr(r[n], 2)}" for n in range(1, p + 2)),
          f"; max |gamma*b.Phi - 1| at order {p+1}: {mp.nstr(r['scaled_top'], 3)}")
    return m_le, r[p + 1]


def main():
    fn, s, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    A, b = read_tableau(fn, s)
    print(f"file {fn}, s = {s}, p = {p}")
    c = [mp.fsum(A[i]) for i in range(s)]
    m_le, m_next = report(A, b, p, "stored")
    rowmax = [max(abs(x) for x in A[i]) for i in range(s)]
    zero_rows = [i + 1 for i in range(s) if rowmax[i] < mp.mpf(10) ** -40]
    zero_nodes = [i + 1 for i in range(s) if abs(c[i]) < mp.mpf(10) ** -40]
    zero_diag = [i + 1 for i in range(s) if abs(A[i][i]) < mp.mpf(10) ** -40]
    print("   zero rows:", zero_rows, " nodes c_i = 0:", zero_nodes, " zero diagonal entries a_ii:", zero_diag)
    print("   c =", [mp.nstr(x, 6) for x in c])
    print("   min |c_i| =", mp.nstr(min(abs(x) for x in c), 4), "; min row max-norm =", mp.nstr(min(rowmax), 4))
    print("   a_11 =", mp.nstr(A[0][0], 8), " b_1 =", mp.nstr(b[0], 8), " a_ss =", mp.nstr(A[s-1][s-1], 8),
          " c_s - 1 =", mp.nstr(c[s-1] - 1, 4), " b_s =", mp.nstr(b[s-1], 20))
    # negative controls
    b2 = list(b); b2[0] += mp.mpf(10) ** -20
    report(A, b2, p, "neg. control: b_1 + 1e-20")
    A2 = [row[:] for row in A]; A2[1][0] += mp.mpf(10) ** -20
    report(A2, b, p, "neg. control: a_21 + 1e-20")
    ok = m_le < mp.mpf(10) ** -25 and m_next > mp.mpf(10) ** -6
    print("VERDICT:", "order exactly p (to the stated tolerances)" if ok else "NOT CONFIRMED")


if __name__ == "__main__":
    main()
