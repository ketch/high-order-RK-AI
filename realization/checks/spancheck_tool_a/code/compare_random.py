"""Check A: adversarial random comparison of spancheck.check against brute_a over F_P (small P, so that conditions
and linear dependences hold by coincidence often) and over Q (degenerate tableaux, b solved to satisfy chosen
subsets of conditions: planted first failures, single failing trees).

Per case: (1) pass/fail agree; (2) first failing order agrees; (3) the reported tree is a failing tree of that order
(brute force) and its residual agrees; (4) evaluated <= 1 + (s+p) + (s+p-1)(s+p)/2, retained <= s+p;
(5) with test=False: number of retained candidates of grade <= g equals rank{J(t): |t| - 1 <= g} for every g
(Lemma 1 as an equality, field case).

usage: python3 compare_random.py MODE NCASES SEED      MODE in {fp, q, planted}
"""
import random
import sys
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, '..', '..', 'tools', 'spancheck')
sys.path.insert(0, TOOL)
sys.path.insert(0, HERE)
import importlib  # noqa: E402
check = importlib.import_module(os.environ.get('SPANMOD', 'spancheck')).check  # noqa: E402
from rings import NumberRing, PrimeField  # noqa: E402
import brute_a as B  # noqa: E402


def rank(rows, F):
    """rank of a list of vectors over F (Q: Fraction; F_P: ints)"""
    rows = [list(r) for r in rows]
    rk, col = 0, 0
    ncol = len(rows[0]) if rows else 0
    P = getattr(F, 'P', None)
    for col in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][col] != 0), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        pv = rows[rk][col]
        ipv = pow(pv, -1, P) if P else 1 / pv
        for i in range(len(rows)):
            if i != rk and rows[i][col] != 0:
                f = rows[i][col] * ipv
                rows[i] = [(x - f * y) % P if P else x - f * y for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def solve_affine(Mrows, rhs, F, rnd):
    """a random solution x of M x = rhs over F (Q or F_P), or None if inconsistent"""
    P = getattr(F, 'P', None)
    m = len(Mrows)
    n = len(Mrows[0]) if m else 0
    aug = [list(r) + [c] for r, c in zip(Mrows, rhs)]
    pivcols, rk = [], 0
    for col in range(n):
        piv = next((i for i in range(rk, m) if aug[i][col] != 0), None)
        if piv is None:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        pv = aug[rk][col]
        ipv = pow(pv, -1, P) if P else 1 / pv
        aug[rk] = [(x * ipv) % P if P else x * ipv for x in aug[rk]]
        for i in range(m):
            if i != rk and aug[i][col] != 0:
                f = aug[i][col]
                aug[i] = [(x - f * y) % P if P else x - f * y for x, y in zip(aug[i], aug[rk])]
        pivcols.append(col)
        rk += 1
    for i in range(rk, m):
        if aug[i][n] != 0:
            return None
    free = [c for c in range(n) if c not in pivcols]
    x = [0] * n
    for c in free:
        x[c] = rnd.randrange(P) if P else Fraction(rnd.randint(-3, 3), rnd.randint(1, 3))
    for i, c in enumerate(pivcols):
        v = aug[i][n] - sum(aug[i][f] * x[f] for f in free)
        x[c] = v % P if P else v
    return x


def joint(t, u, p, F):
    e = F.conv(Fraction(B.order(t), B.gamma(t)))
    pol = [F.conv(0)] * p
    pol[B.order(t) - 1] = e
    return list(u) + pol


def make_A(s, kind, vals, rnd):
    A = [[0] * s for _ in range(s)]
    for i in range(s):
        jmax = i if kind == 'erk' else (i + 1 if kind == 'dirk' else s)
        for j in range(jmax):
            A[i][j] = rnd.choice(vals)
    # degeneracies: copy a row, or zero a row, sometimes
    if s >= 3 and rnd.random() < 0.3:
        i = rnd.randrange(1, s)
        k = rnd.randrange(0, i)
        if kind == 'full':
            A[i] = list(A[k])
        else:
            A[i] = A[k][:k + (1 if kind == 'dirk' else 0)] + [0] * (s - k - (1 if kind == 'dirk' else 0))
    if s >= 2 and rnd.random() < 0.15:
        A[rnd.randrange(s)] = [0] * s
    return A


def run_case(A, b, p, F, R, T, conv_R):
    s = len(b)
    AR = [[conv_R(A[i][j]) for j in range(s)] for i in range(s)]
    bR = [conv_R(x) for x in b]
    res = check(AR, bR, p, R, True)
    Ab = [[F.conv(A[i][j]) for j in range(s)] for i in range(s)]
    bb = [F.conv(x) for x in b]
    bres = B.residuals(Ab, bb, p, F, T)
    fo, bad = B.first_failure(bres, p, T)
    errs = []
    if res['ok'] != (fo is None):
        errs.append('pass/fail differ: spancheck ok=%s, brute first failure %s' % (res['ok'], fo))
    elif fo is not None:
        if res['fail_order'] != fo:
            errs.append('fail order %s vs brute %s' % (res['fail_order'], fo))
        t = res['tree']
        if t not in bres or B.order(t) != res['fail_order']:
            errs.append('reported tree %r not a tree of order %s' % (t, res['fail_order']))
        elif bres[t] == 0:
            errs.append('reported tree %r holds in brute force' % (t,))
        else:
            rr = res['residual']
            rv = Fraction(rr[0][0], rr[1]) if isinstance(rr, tuple) else rr
            if F.conv(rv) != bres[t]:
                errs.append('residual %s vs brute %s' % (rv, bres[t]))
    bound = 1 + (s + p) + (s + p - 1) * (s + p) // 2
    if res['evaluated'] > bound or res['retained'] > s + p:
        errs.append('size bound violated: %d evaluated (bound %d), %d retained' % (res['evaluated'], bound,
                                                                                  res['retained']))
    # Lemma 1 as equality: dims
    r0 = check(AR, bR, p, R, False)
    U = {}

    def u(t):
        if t in U:
            return U[t]
        v = [F.conv(1)] * s
        for c in t:
            uc = u(c)
            Auc = [F.norm(sum(Ab[i][j] * uc[j] for j in range(s))) for i in range(s)]
            v = [F.norm(x * y) for x, y in zip(v, Auc)]
        U[t] = v
        return v
    rows = []
    for g in range(p):
        rows += [joint(t, u(t), p, F) for t in T[g + 1]]
        rk = rank(rows, F)
        nret = sum(1 for gg in r0['grades'] if gg <= g)
        if rk != nret:
            errs.append('grade %d: rank of all J(t) = %d, retained = %d' % (g, rk, nret))
    return res, fo, errs


def main():
    mode, n, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rnd = random.Random(seed)
    T = B.trees_by_order(9)
    nerr, stats = 0, {}
    for case in range(n):
        if mode == 'fpdeep2':
            P = rnd.choice([101, 103])
            F, R = B.Fp(P), PrimeField(P)
            p = 7
            s = rnd.randint(40, 95)
            vals = list(range(P)) + [0] * P
            conv_R = lambda x, P=P: x % P  # noqa: E731
        elif mode == 'fpdeep':
            P = rnd.choice([11, 13, 17, 101])
            F, R = B.Fp(P), PrimeField(P)
            p = rnd.randint(6, 8)
            s = rnd.randint(40, 95)
            vals = [0, 0, 1, 2, P - 1, rnd.randrange(P), rnd.randrange(P)]
            conv_R = lambda x, P=P: x % P  # noqa: E731
        elif mode in ('fp', 'fpbig'):
            P = rnd.choice([11, 13, 17])
            F, R = B.Fp(P), PrimeField(P)
            p = rnd.randint(2, min(P - 1, 8 if mode == 'fp' else 7))
            s = rnd.randint(1, 7) if mode == 'fp' else rnd.randint(8, 24)
            vals = [0, 0, 1, 2, P - 1, rnd.randrange(P), rnd.randrange(P)]
            conv_R = lambda x, P=P: x % P  # noqa: E731
        else:
            F, R = B.Qf(), NumberRing([0, 1])
            p = rnd.randint(2, 7 if mode == 'q' else 6)
            s = rnd.randint(1, 8) if mode == 'q' else rnd.randint(6, 14)
            vals = [0, 0, 1, -1, Fraction(1, 2), Fraction(-1, 2), 2, Fraction(1, 3), Fraction(2, 3)]
            conv_R = lambda x: R.from_rational(x)  # noqa: E731
        kind = rnd.choice(['erk', 'dirk', 'full'])
        A = make_A(s, kind, vals, rnd)
        Ab = [[F.conv(A[i][j]) for j in range(s)] for i in range(s)]
        # trees to satisfy
        q = rnd.randint(0, p) if mode not in ('fpdeep', 'fpdeep2') else rnd.randint(p - 3 if mode == 'fpdeep' else p - 2, p)
        want = [t for k in range(1, q + 1) for t in T[k]]
        if mode in ('planted', 'fpdeep', 'fpdeep2') and q < p:
            nxt = list(T[q + 1])
            drop = rnd.choice(nxt)
            want += [t for t in nxt if t != drop]
        elif q < p:
            want += [t for t in T[q + 1] if rnd.random() < 0.6]
        rnd.shuffle(want)
        # solve for b (drop constraints greedily until consistent)
        U = B.residuals(Ab, [F.conv(0)] * s, p, F, T)  # residuals with b = 0 are -1/gamma
        # need u(t): recompute
        Uv = {}

        def u(t):
            if t in Uv:
                return Uv[t]
            v = [F.conv(1)] * s
            for c in t:
                uc = u(c)
                Auc = [F.norm(sum(Ab[i][j] * uc[j] for j in range(s))) for i in range(s)]
                v = [F.norm(x * y) for x, y in zip(v, Auc)]
            Uv[t] = v
            return v
        b = None
        while b is None:
            M = [u(t) for t in want]
            rhs = [F.inv_int(B.gamma(t)) for t in want]
            b = solve_affine(M, rhs, F, rnd) if want else [F.conv(Fraction(rnd.randint(-2, 2), rnd.randint(1, 2)))
                                                         for _ in range(s)]
            if b is None:
                want = want[:-1]
        del U
        res, fo, errs = run_case(A, b, p, F, R, T, conv_R)
        key = ('pass' if fo is None else 'fail@%d' % fo)
        stats[key] = stats.get(key, 0) + 1
        if errs:
            nerr += 1
            print('CASE %d (%s, s=%d, p=%d, %s): %s' % (case, F.name, s, p, kind, '; '.join(errs)))
            print('  A =', A, ' b =', b)
    print('[%s] mode %s, %d cases, seed %d: %d with discrepancies; outcomes %s' % (os.environ.get('SPANMOD', 'spancheck'), mode, n, seed, nerr,
                                                                            dict(sorted(stats.items()))))
    return 1 if nerr else 0


if __name__ == '__main__':
    sys.exit(main())
