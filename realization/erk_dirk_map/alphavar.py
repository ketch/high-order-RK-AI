"""Is the Riemann-Liouville order al of the opening rows a free parameter of the DIRK family? [N]

At a stored DIRK (options keepO fixzeros: the explicit stages stay explicit, which makes the point smooth), take a basis
K_f of the kernel of the Jacobian of the caterpillar conditions (second.py), move to x0 + eps K_f (eps = 1e-24, so the
conditions hold to O(eps^2) = 1e-48, below the rank thresholds), and recompute al of the rows of stages 4 and 5 at both
ends with rows.scan. Prints (al(eps) - al(0))/eps for each kernel direction: a nonzero value means that al varies along
the family. Positive control: for an explicit method al stays 0 (the opening lemma).

Usage (repository root): python3 realization/erk_dirk_map/alphavar.py NAME [keepO] [fixzeros]
"""
import random
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tangent as T  # noqa: E402
import rows as RW  # noqa: E402

R = T.R
EPSEXP = 24


def main():
    name = sys.argv[1]
    keepO = "keepO" in sys.argv[2:]
    nm, f, s, p, kind, digits = T.FILES[name]
    R.METHODS[nm] = (f, s, p, kind, digits, "")
    M = R.Method(nm)
    A, b, c = M.A, M.b, M.c
    idx = T.unknowns(M, kind, keepO)
    nA = len(idx)
    n = nA + s
    rng = random.Random(7)
    L = p - 1
    N = n + 30
    one = R.zeros(s)
    one.fill(R.ONE)
    rows = []
    for _ in range(N):
        co = [(rng.randint(-3, 3), rng.randint(-3, 3), rng.randint(1, 4) * rng.choice((-1, 1))) for _ in range(L)]
        right = [None] * (L + 1)
        right[L] = one.copy()
        for k in range(L - 1, -1, -1):
            al, be, ga = co[k]
            right[k] = al * R.matmul(A, right[k + 1]) + be * R.mul(c, right[k + 1]) + ga * right[k + 1]
        left = [None] * (L + 1)
        left[0] = b.copy()
        for k in range(L):
            al, be, ga = co[k]
            left[k + 1] = al * R.matmul(A.T, left[k]) + be * R.mul(c, left[k]) + ga * left[k]
        g = R.zeros(n)
        for k in range(L):
            al, be, ga = co[k]
            lk, rk = left[k], right[k + 1]
            for t, (i, j) in enumerate(idx):
                g[t] += (al * lk[i] * rk[j] + be * lk[i] * rk[i]) >> R.BITS
        for i in range(s):
            g[nA + i] = right[0][i]
        m = max(abs(x) for x in g)
        if m:
            rows.append((g << R.BITS) // m)
    if keepO:
        g = R.zeros(n)
        for t, (i, j) in enumerate(idx):
            if i == s - 1:
                g[t] = R.ONE
        rows.append(g)
    V = R.zeros(n, len(rows))
    for k, g in enumerate(rows):
        V[:, k] = g
    piv, B, small, large = R.echelon(V, R.ONE // 10 ** 30)
    r = len(piv)
    free = [i for i in range(n) if i not in set(piv)]
    order = sorted(range(r), key=lambda k: -piv[k])
    print(f"{name} keepO={keepO} fixzeros={T.FIXZEROS}: unknowns {n}, rank {r}, kernel dimension {len(free)}", flush=True)

    def opening(Am):
        cm = Am.sum(axis=1)
        L0 = RW.scan(Am, cm, one, p, digits, "", quiet=True)
        Ar = Am.T[::-1, ::-1].copy()
        zr = M.b[::-1].copy() if Am is A else None
        return L0, Ar, cm
    base_left = RW.scan(A, c, one, p, digits, "", quiet=True)
    Ar, cr, zr = M.reflected()
    base_right = RW.scan(Ar, cr, zr, p, digits, "", quiet=True)
    stages = [m for m in (4, 5) if m in base_left] + [m for m in (4, 5) if m in base_right]
    print("   al at x0: left " + ", ".join(f"stage {m}: {mp.nstr(base_left[m][1], 12)}" for m in (4, 5) if m in base_left)
          + "; right " + ", ".join(f"stage {m}: {mp.nstr(base_right[m][1], 12)}" for m in (4, 5) if m in base_right), flush=True)
    eps = R.ONE // 10 ** EPSEXP
    for fi in free:
        v = R.zeros(n)
        v[fi] = R.ONE
        for k in order:
            i0 = piv[k]
            acc = sum((B[i, k] * v[i]) >> R.BITS for i in range(i0 + 1, n))
            v[i0] = -((acc << R.BITS) // B[i0, k])
        vm = max(abs(x) for x in v)
        v = (v << R.BITS) // vm
        A1 = A.copy()
        for t, (i, j) in enumerate(idx):
            A1[i, j] = A1[i, j] + ((v[t] * eps) >> R.BITS)
        b1 = b.copy()
        for i in range(s):
            b1[i] = b1[i] + ((v[nA + i] * eps) >> R.BITS)
        c1 = A1.sum(axis=1)
        L1 = RW.scan(A1, c1, one, p, digits, "", quiet=True)
        Ar1 = A1.T[::-1, ::-1].copy()
        cr1 = (R.ONE - c1)[::-1].copy()
        zr1 = b1[::-1].copy()
        R1 = RW.scan(Ar1, cr1, zr1, p, digits, "", quiet=True)
        out = []
        for side, base, new in (("left", base_left, L1), ("right", base_right, R1)):
            for m in (4, 5):
                if m in base and m in new:
                    d = (new[m][1] - base[m][1]) * mp.mpf(10) ** EPSEXP
                    out.append(f"{side} {m}: {mp.nstr(d, 6)} (fit {mp.nstr(new[m][3], 2)})")
        print(f"   direction {fi}: d al / d eps = " + "; ".join(out), flush=True)


if __name__ == "__main__":
    main()
