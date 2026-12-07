"""Random prepared systems and actual methods.   Run: python3 test_random.py SEED TRIALS    and    python3 test_random.py methods
Random systems (type I, k = 6, field with 101 elements): g <= 3 free rows with functionals from a library; after each step all 101 nodes are tried,
and a possible new stage is added (V_{k+2} preferred, else V_{k+1}); sometimes a random admissible stage is added, which can be old or down."""
import sys, glob, os, re, collections
from build import *
from count_own import notes, better
redraw = [0]
def library(S):
    k, P, r = S.k, S.P, S.rng; inv = lambda x: pow(int(x), -1, P)
    def one():
        t = r.randrange(6); xi = r.choice([5, 7]); v = [0]*(k + 1)
        if t < 4: i = r.randrange(5); return [pow(xi, j + i, P)*inv(factorial(j + i)) % P for j in range(k + 1)]
        if t == 4: v[r.choice([1, 1, 2, 3])] = 1; return v
        v[r.choice([k, k - 1])] = 1; return v
    u = one()
    if r.random() < .4: a = S.r(); u = [(x + a*y) % P for x, y in zip(u, one())]
    return u
def trial(seed, k=6, P=101, nb=42):
    S = Sys(P, k, 1, seed); S.base(nb); r = S.rng; frees = r.choice([2, 2, 3]); bs = r.choice([2, 2, 3, 4]); nodes = [0, 5, 7, 9, 11, 13]
    for step in range(14):
        res = analyze(S, True); g, h = res['g'], res['h']
        if len(res['Z']) == k: break
        if g < frees and (g == 0 or r.random() < .45):
            S.add(r.choice(nodes[3:]), k, [library(S)] if r.random() < .8 else [], 'free', need=None)
            if not S.f2(): return None
            continue
        Fs = S.F(k + 1); done = False
        if r.random() < .25:                                                  # an arbitrary admissible stage
            c = r.choice(nodes); a, z, _ = S.sample(c, k + 1 if h < bs else k + 2, None, Fs); keep = S.A, S.d, S.z, list(S.log); S.append(a, c, z, 'any')
            if S.f2(): continue
            S.A, S.d, S.z, S.log = keep                                       # it copies an earlier stage
        for lev in ((k + 2, k + 1) if h < bs else (k + 2,)):
            cs = [c for c in range(P) if S.new_possible(c, lev, res['Z'], Fs)]
            if cs:
                c = r.choice([x for x in cs if x in nodes] or cs); keep = S.A, S.d, S.z, list(S.log)
                while True:                                                   # a random solution can be old, with probability about 1/P; then draw again
                    a, z, _ = S.sample(c, lev, None, Fs); S.append(a, c, z, 'new'); grew = len(analyze(S, False)['Z']) > len(res['Z'])
                    if grew: assert S.f2(); break                             # a row with new moments cannot violate (F2)
                    redraw[0] += 1; S.A, S.d, S.z, S.log = keep[:3] + (list(keep[3]),)
                done = True; break
        if not done:
            c = r.choice(nodes); lev = k + 1 if h < bs else k + 2; a, z, _ = S.sample(c, lev, None, Fs); S.append(a, c, z, 'other')
            if not S.f2(): return res                                         # (usually) only copies of earlier stages are left
    return analyze(S, S.f2())
def methods():
    def ext(p, P):
        ns = range(1, p + 1); n = 1 + sum(x - 1 for x in ns); A = np.zeros((n, n), dtype=I64); c = np.zeros(n, dtype=I64); b = np.zeros(n, dtype=I64); i = 1; inv = lambda x: pow(x % P, -1, P)
        for x in ns:
            w = 1
            for y in ns:
                if y != x: w = w*x*inv(x - y) % P
            idx = [0] + list(range(i, i + x - 1)); i += x - 1
            for l, s in enumerate(idx): b[s] = (b[s] + w*inv(x)) % P; c[s] = l*inv(x) % P; A[s, idx[:l]] = inv(x)
        return A, c, b, np.ones(n, dtype=I64)
    def run(A, c, z, o, P, p, name):
        S = Sys(P, 5, o, 0); S.A, S.d, S.z = A, c, z; assert S.f2(); out = []
        for k in range(2, p - 2):
            r = analyze(S, True, kk=k); assert r['N'] >= min(k, p - k), (name, k)
            if k >= 5: assert r['N'] <= better(min(r['g'], 6), min(r['h'], 6)) or max(r['g'], r['h']) > 6
            out.append((k, r['g'], r['h'], r['N'], max([x[2] for x in r['runs']] or [0])))
        print(name, '(k, g, h, N, largest exact block):', out, flush=True)
    for p in (10, 12):
        P = 1000003; A, c, b, z = ext(p, P); run(A, c, z, 1, P, p, f'extrapolation p={p}, columns'); run(A.T[::-1, ::-1].copy(), (1 - c[::-1]) % P, b[::-1].copy(), 0, P, p, f'extrapolation p={p}, rows')
    here = os.path.dirname(os.path.abspath(__file__)); files = sorted(glob.glob(here + '/../order10_short/*_F*.txt')); assert files
    for fn in files:
        P = int(re.search(r'F(\d+)_', fn)[1]); n = 14; A = np.zeros((n, n), dtype=I64); Y = {x: np.zeros(n, dtype=I64) for x in ('b', 'c', 'eta')}
        for l in open(fn):
            w = l.split()
            if w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = int(w[3]) % P
            elif w[0] in Y: Y[w[0]][int(w[1])-1] = int(w[2]) % P
        run(A, Y['c'], Y['eta'], 1, P, 10, os.path.basename(fn) + ' columns'); run(A.T[::-1, ::-1].copy(), (1 - Y['c'][::-1]) % P, Y['b'][::-1].copy(), 1, P, 10, os.path.basename(fn) + ' rows')
if __name__ == '__main__':
    if sys.argv[1] == 'methods': methods(); sys.exit()
    s0, T = int(sys.argv[1]), int(sys.argv[2]); stat = collections.Counter(); best = {}; kinds = collections.Counter(); used = 0
    for s in range(s0, s0 + T):
        r = trial(s)
        if r is None or not r['events']: continue
        used += 1; g, h = r['g'], r['h']; assert r['N'] <= better(g, h) if h else True
        if r['N'] > best.get((g, h), 0): best[g, h] = r['N']
        for x in r['runs']: stat[x] += 1
        for e in r['events']: kinds[e[1]] += 1
    print('old samples drawn again:', redraw[0]); print(used, 'systems; largest N for (g, h):', dict(sorted(best.items()))); print('kinds of stages:', dict(kinds)); print('(kappa, X != 0, position in exact block): count', dict(sorted(stat.items())))
