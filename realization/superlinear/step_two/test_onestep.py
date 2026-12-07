"""Lemmas 1-4 and the count of NOTES.md from the definitions, exact modulo primes.   Run: python3 test_onestep.py
minimal=True: (F2) holds, so the statements for X = 0 and the count N <= N(g,h) are asserted too."""
import random, glob, re, os
import test_interval as t
from count import N as Nmax
cnt = {}
def run(A, d, z, K, o, name, minimal):
    P = t.P; n = len(d); F, _ = t.spaces(A, d, z, K); pw = []; v = z; out = []
    for j in range(K + 1): v = [x*y % P for x, y in zip(d, v)]; pw.append(v[o:])
    m = n - o; V = [t.perp([v[o:] for v in S], m) for S in F]
    im = lambda r, q: [sum(x*y for x, y in zip(r, v)) % P for v in pw[:q]]
    for k in range(2, K - 1):
        Z = {}; W = {}; kap = blk = one = used = v1 = frees = 0; X = False
        for s in range(m):
            if s not in V[k]: continue
            if len(Z) == k: break                                        # nothing new is possible any more
            z1 = t.addf(Z, im(V[k][s], k)); fr = s not in V[k+1]; b = not fr and s not in V[k+2]
            w1 = not fr and t.addf(W, im(V[k+1][s], k + 1)); assert not (z1 and not fr and not w1)
            new = len(Z) - len(W); assert new >= 0 or len(Z) == k
            X = X or not z1
            if minimal and not fr and not used: assert b, (name, k, 'first row of V_{k+1} is not a b-stage')
            used += b; v1 += not fr; frees += fr
            if fr or new != kap: blk = one = 0
            elif b: blk = 0; one += z1
            elif z1: blk += 1; one += 1
            kap = new
            if kap == 0: assert one <= 1
            assert blk <= 2*kap + 1, (name, k, s)
            if minimal and not X:
                assert blk <= 2*kap
                if used == 1: assert v1 <= 3, (name, k)
                if frees == 1 and k >= 5: assert len(Z) <= 3
            key = (kap, 'X' if X else '-', blk); cnt[key] = cnt.get(key, 0) + 1
        if minimal:
            g, h = len(V[k]) - len(V[k+1]), len(V[k+1]) - len(V[k+2])
            if k >= 5: assert len(Z) <= Nmax(g, h), (name, k, g, h, len(Z))
            out.append((k, g, h, len(Z), Nmax(g, h)))
    return out
if __name__ == '__main__':
    for p in (8, 10, 11):
        A, c, b = t.extrap(p, range(1, p + 1)); run(A, c, [1]*len(c), p - 1, 1, f'col{p}', True)
        At, dt, zt = t.transpose(A, c, b); run(At, dt, zt, p - 1, 0, f'row{p}', True)
    here = os.path.dirname(os.path.abspath(__file__)); big = t.P; files = sorted(glob.glob(here + '/../../checks/order10_short/*_F*.txt')); assert files
    for fn in files:
        t.P = P = int(re.search(r'F(\d+)_', fn)[1]); n = 14
        A = [[0]*n for _ in range(n)]; Y = {x: [0]*n for x in ('b', 'c', 'eta')}
        for l in open(fn):
            w = l.split()
            if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = int(w[3])
            elif w[0] in Y: Y[w[0]][int(w[1])-1] = int(w[2])
        At = [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]
        r = run(A, Y['c'], Y['eta'], 9, 1, fn, True); run(At, [(1-x) % P for x in Y['c']][::-1], Y['b'][::-1], 9, 1, fn, True)
    print(len(files), 'tableaux with 14 stages, order 10; the last: (k, g, h, number of functionals, N(g,h)) =', r); t.P = big
    random.seed(2); R = random.randrange
    for trial in range(4000):
        n = R(5, 14); nodes = [R(t.P) for _ in range(R(1, 4))] + [0]; dens = random.choice((.2, .4, .7, 1))
        A = [[R(1, t.P) if j < i and random.random() < dens else 0 for j in range(n)] for i in range(n)]
        run(A, [random.choice(nodes) for _ in range(n)], [R(t.P) for _ in range(n)], R(5, 11), 0, 'random', False)
    print('(kappa, zero-moment rows?, position in exact block): stages', dict(sorted(cnt.items()))); print('all assertions hold')
