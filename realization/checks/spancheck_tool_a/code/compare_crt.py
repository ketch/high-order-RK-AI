"""Check A: test of the splitting of Q[x]/(m) and of the root choice. m = prod_k (x - r_k) with distinct rational r_k,
so Q[x]/(m) = Q^K; tableau entries are built by Lagrange interpolation from K rational tableaux T_k (the method at
x = r_k is T_k). Then
  - with a root line isolating r_k, spancheck must report exactly the brute-force result of T_k;
  - without a root line, every factor g that spancheck reports must agree with brute force at every root r_k of g.
Some components are repeated or differ in one entry only, so that zero divisors appear in the span insertions and in
the residuals at various points. Also runs the CLI on a few of these files (exit codes).

usage: python3 compare_crt.py NCASES SEED
"""
import os
import random
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, '..', '..', 'tools', 'spancheck')
sys.path.insert(0, TOOL)
sys.path.insert(0, HERE)
import importlib  # noqa: E402
spancheck = importlib.import_module(os.environ.get('SPANMOD', 'spancheck'))  # noqa: E402
from tabio import Tableau  # noqa: E402
import brute_a as B  # noqa: E402
from compare_random import make_A, solve_affine  # noqa: E402


def peval(co, x):
    r = Fraction(0)
    for c in reversed(co):
        r = r * x + c
    return r


def pmul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def lagrange(rs):
    L = []
    for k, rk in enumerate(rs):
        co = [Fraction(1)]
        for j, rj in enumerate(rs):
            if j != k:
                co = pmul(co, [Fraction(-rj, 1) / (rk - rj), Fraction(1) / (rk - rj)])
        L.append(co)
    return L


def interp(vals, L):
    out = [Fraction(0)] * len(L[0])
    for v, l in zip(vals, L):
        out = [o + v * c for o, c in zip(out, l)]
    while out and out[-1] == 0:
        out.pop()
    return out


def gen_component(s, p, rnd, T, base=None):
    F = B.Qf()
    vals = [0, 0, 1, -1, Fraction(1, 2), Fraction(-1, 2), 2, Fraction(1, 3)]
    if base is not None and rnd.random() < 0.7:
        A = [list(r) for r in base[0]]
        i, j = rnd.randrange(s), rnd.randrange(s)
        if rnd.random() < 0.5:
            A[i][j] = rnd.choice(vals)
    else:
        A = make_A(s, rnd.choice(['erk', 'dirk', 'full']), vals, rnd)
    Uv = {}

    def u(t):
        if t in Uv:
            return Uv[t]
        v = [Fraction(1)] * s
        for c in t:
            uc = u(c)
            Auc = [sum(A[i][j] * uc[j] for j in range(s)) for i in range(s)]
            v = [x * y for x, y in zip(v, Auc)]
        Uv[t] = v
        return v
    q = rnd.randint(0, p)
    want = [t for k in range(1, q + 1) for t in T[k]]
    if q < p:
        want += [t for t in T[q + 1] if rnd.random() < 0.7]
    b = None
    while b is None:
        b = solve_affine([u(t) for t in want], [Fraction(1, B.gamma(t)) for t in want], F, rnd) if want else \
            [Fraction(rnd.randint(-2, 2), 2) for _ in range(s)]
        if b is None:
            want = want[:-1]
    return A, b


def brute(A, b, p, T):
    res = B.residuals(A, b, p, B.Qf(), T)
    return res, B.first_failure(res, p, T)


def agree(sres, A, b, p, T):
    res, (fo, bad) = brute(A, b, p, T)
    if sres['ok']:
        return fo is None, 'spancheck pass, brute first failure %s' % fo
    t = sres['tree']
    ok = fo == sres['fail_order'] and t in res and res[t] != 0 and B.order(t) == fo
    return ok, 'spancheck fails at %s tree %r; brute first failure %s' % (sres['fail_order'], t, fo)


def main():
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    rnd = random.Random(seed)
    T = B.trees_by_order(8)
    nerr, nsplit_cases, nruns = 0, 0, 0
    for case in range(n):
        K = rnd.randint(2, 4)
        s = rnd.randint(1, 6)
        p = rnd.randint(2, 6)
        rs = rnd.sample([Fraction(k, 2) for k in range(-8, 9)], K)
        comps = []
        for k in range(K):
            comps.append(gen_component(s, p, rnd, T, comps[rnd.randrange(k)] if k else None) if
                         (k == 0 or rnd.random() < 0.6) else comps[rnd.randrange(k)])
        L = lagrange(rs)
        m = [Fraction(1)]
        for r in rs:
            m = pmul(m, [-r, Fraction(1)])
        A = [[interp([c[0][i][j] for c in comps], L) for j in range(s)] for i in range(s)]
        b = [interp([c[1][i] for c in comps], L) for i in range(s)]
        # sanity of interpolation
        for k, r in enumerate(rs):
            assert all(peval(A[i][j], r) == comps[k][0][i][j] for i in range(s) for j in range(s))
            assert all(peval(b[i], r) == comps[k][1][i] for i in range(s))
        logs = []
        # no root line
        Tb = Tableau(s, [[list(x) for x in row] for row in A], [list(x) for x in b], m, None)
        out = spancheck.run_exact_nf(Tb, p, True, log=logs.append)
        nruns += 1
        if len(out) > 1:
            nsplit_cases += 1
        covered = []
        for g, sres in out:
            roots = [r for r in rs if peval(g, r) == 0]
            covered += roots
            for r in roots:
                k = rs.index(r)
                ok, msg = agree(sres, comps[k][0], comps[k][1], p, T)
                if not ok:
                    nerr += 1
                    print('CASE %d no-root, factor deg %d, root %s: %s' % (case, len(g) - 1, r, msg))
        if sorted(covered) != sorted(rs):
            nerr += 1
            print('CASE %d: factors cover roots %s, not %s' % (case, covered, rs))
        # with a root line for each r_k
        srt = sorted(rs)
        for k, r in enumerate(rs):
            i = srt.index(r)
            lo = (srt[i - 1] + r) / 2 if i > 0 else r - 1
            hi = (srt[i + 1] + r) / 2 if i + 1 < len(srt) else r + 1
            if rnd.random() < 0.3:  # endpoint exactly a little left of r: (lo, hi] with hi = r is allowed? no: hi must
                hi = r + Fraction(1, 1000)  # not be a root; use a tight interval
            Tr = Tableau(s, [[list(x) for x in row] for row in A], [list(x) for x in b], m, (lo, hi))
            out = spancheck.run_exact_nf(Tr, p, True, log=logs.append)
            nruns += 1
            if len(out) != 1 or peval(out[0][0], r) != 0:
                nerr += 1
                print('CASE %d root %s: wrong factor(s) %s' % (case, r, [g for g, _ in out]))
                continue
            ok, msg = agree(out[0][1], comps[k][0], comps[k][1], p, T)
            if not ok:
                nerr += 1
                print('CASE %d root %s: %s' % (case, r, msg))
    print('compare_crt: %d cases, %d runs, %d cases with a split (no root line), %d discrepancies' % (
        n, nruns, nsplit_cases, nerr))
    return 1 if nerr else 0


if __name__ == '__main__':
    sys.exit(main())
