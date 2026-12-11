"""Batch tests of Lemma G (lemG_test.py) on
  known   : the RKN methods in realization/rkn/methods_known and realization/rkn/methods
            (rational files modulo two primes [M]; decimal files in mpmath [N])
  rkq     : the exact rational RK methods of realization/nonlinear/build/methods turned into RKN methods
            (abar = A^2, bbar = b A, d = b, c = A 1; HNW (14.5)), modulo two primes [M]
  built P1 P2 SEEDS : RK methods of orders P1..P2 built modulo 2147483579 by realization/nonlinear/build (plans.method,
            seed ranges 100 i .. 100 i + 59 for i < SEEDS), turned into RKN methods, modulo the same prime [M]
  combo p N : N random affine combinations (direct sums, then reduced) of 2 or 3 exact methods of order >= p [M]
  raw p tol FILES : raw double solutions (realization/rkn search output), mpmath 30 digits, absolute rank tolerance tol [N]
Usage: python3 run_tests.py known | rkq | built P1 P2 SEEDS | raw p tol FILES
Set NLBUILD to a private copy of realization/nonlinear/build and NUMBA_CACHE_DIR to a scratch folder before 'built'.
"""
import sys, os, glob, re, json
sys.dont_write_bytecode = True
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lemG_test as L

ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
PRIMES = (2147483629, 2147483587)


def line(name, p, r):
    v = r['G_viol']
    return (f"{name:55s} p={p:3d} n={r['n']:4d} red={r['nred']:4d} S={int(r['start'])} E={int(r['end'])} "
            f"order={'ok' if r['order_ok'] else 'FAIL'} L1={'ok' if r['lemma1'] else 'FAIL'} "
            f"L2={'ok' if r['lemma2'] else 'FAIL'} G:{r['G_ncases']:3d} cases, min margin {r['G_min_margin']}, "
            f"viol {v if v else 'none'} | inc(k=j0+1,j0+2) {r['outside']}")


def order_of(fn):
    m = re.search(r'_o(\d+)_', fn) or re.search(r'_p(\d+)_', fn) or re.search(r'order(\d+)', fn)
    return int(m[1])


def known():
    files = sorted(glob.glob(os.path.join(ROOT, 'rkn', 'methods_known', '*.txt')) +
                   glob.glob(os.path.join(ROOT, 'rkn', 'methods', '*.txt')))
    for fn in files:
        p = order_of(os.path.basename(fn))
        if p < 3:
            continue
        A, c, d, b = L.read_rkn(fn)
        vals = [x for r in A for x in r] + c + d + b
        name = os.path.basename(fn)
        if all(re.fullmatch(r'-?\d+(/\d+)?', x) for x in vals):
            for P in PRIMES:
                r = L.analyze(L.ModP(P), L.exactify(A), L.exactify(c), L.exactify(d), L.exactify(b), p, verbose=False)
                print(line(name + f' [M {P}]', p, r), flush=True)
        else:
            F = L.MP()
            r = L.analyze(F, A, c, d, b, p, verbose=False)
            kept = [g[0] for g in F.gaps if g[0] is not None]; dropped = [g[1] for g in F.gaps if g[1] is not None]
            import mpmath
            print(line(name + ' [N]', p, r) + f" | sv kept >= {mpmath.nstr(min(kept), 2)}, dropped <= "
                  f"{mpmath.nstr(max(dropped), 2) if dropped else None}", flush=True)


def rkq():
    for fn in sorted(glob.glob(os.path.join(ROOT, 'nonlinear', 'build', 'methods', '*.txt'))):
        p = order_of(os.path.basename(fn))
        A, bw = L.read_rk(fn)
        A2, c, d, bb = L.rk_to_rkn(A, bw)
        for P in PRIMES:
            r = L.analyze(L.ModP(P), A2, c, d, bb, p, verbose=False)
            print(line('RK->RKN ' + os.path.basename(fn) + f' [M {P}]', p, r), flush=True)


def built(p1, p2, nseeds):
    # NLBUILD: a private copy of realization/nonlinear/build (plans.py, nl.py, game.py, sequences_*.jsonl,
    # dense_plans.json), so that nothing is written into the repository folder of the builder
    os.chdir(os.environ['NLBUILD'])
    sys.path.insert(0, os.getcwd())
    from plans import load, method, P
    T_ = load(); D = json.load(open('dense_plans.json'))
    F = L.ModP(P)
    for p in range(p1, p2 + 1):
        seen = set()
        for i in range(nseeds):
            try:
                A, w, info = method(p, T_, D, seeds=range(100 * i, 100 * i + 60))
            except Exception as e:
                print(f'p={p} seeds {100*i}..: no method ({e})', flush=True)
                continue
            A = np.asarray(A, dtype=np.int64) % P; w = np.asarray(w, dtype=np.int64) % P
            key = (A.tobytes(), w.tobytes())
            if key in seen:
                continue
            seen.add(key)
            n = len(w)
            A2 = F.mul(A, A); c = A.sum(axis=1) % P; bb = F.mul(w.reshape(1, n), A)[0]
            fr = lambda M: [[Fraction(int(x)) for x in r] for r in M]
            r = L.analyze(F, fr(A2), [Fraction(int(x)) for x in c], [Fraction(int(x)) for x in w],
                          [Fraction(int(x)) for x in bb], p, verbose=False)
            print(line(f'built p={p} seeds {info["seeds"]} (+{100*i})', p, r), flush=True)


def direct_sum(tabs, weights):
    """(A1+A2+..., C1+C2+..., eta = 1, d = (w1 d1, w2 d2, ...), b likewise): a generalized tableau of the common order
    when the weights sum to 1 (every word value is the weighted sum of the values of the parts)"""
    n = sum(len(t[1]) for t in tabs)
    A = [[Fraction(0)] * n for _ in range(n)]
    c, d, b = [], [], []
    o = 0
    for (Ai, ci, di, bi), w in zip(tabs, weights):
        m = len(ci)
        for i in range(m):
            for j in range(m):
                A[o + i][o + j] = Ai[i][j]
        c += list(ci); d += [w * x for x in di]; b += [w * x for x in bi]
        o += m
    return A, c, d, b


def combo(p, ntrials, seed=1):
    """random affine combinations (direct sums) of pairs and triples of exact methods of order >= p, analyzed as order p"""
    import random
    rng = random.Random(seed)
    srcs = []
    for fn in sorted(glob.glob(os.path.join(ROOT, 'rkn', 'methods_known', '*.txt'))):
        q = order_of(os.path.basename(fn))
        A, c, d, b = L.read_rkn(fn)
        vals = [x for r in A for x in r] + c + d + b
        if q >= p and all(re.fullmatch(r'-?\d+(/\d+)?', x) for x in vals):
            srcs.append((os.path.basename(fn), (L.exactify(A), L.exactify(c), L.exactify(d), L.exactify(b))))
    for fn in sorted(glob.glob(os.path.join(ROOT, 'nonlinear', 'build', 'methods', '*.txt'))):
        q = order_of(os.path.basename(fn))
        if q >= p:
            A, bw = L.read_rk(fn)
            srcs.append(('RK->RKN ' + os.path.basename(fn), L.rk_to_rkn(A, bw)))
    print(f'p={p}: {len(srcs)} sources: {[s[0] for s in srcs]}', flush=True)
    P = PRIMES[0]
    for t in range(ntrials):
        r_ = rng.choice([2, 3]) if len(srcs) >= 3 else 2
        pick = rng.sample(range(len(srcs)), min(r_, len(srcs)))
        w = [Fraction(rng.randint(1, 10 ** 6), rng.randint(1, 10 ** 6)) for _ in pick[:-1]]
        w.append(1 - sum(w))
        A, c, d, b = direct_sum([srcs[i][1] for i in pick], w)
        r = L.analyze(L.ModP(P), A, c, d, b, p, verbose=False)
        print(line(f'combo p={p} ' + '+'.join(str(i) for i in pick) + f' [M {P}]', p, r) +
              f" | d={r['d'][:p+1]} dh={r['dh'][:p+1]}", flush=True)


def read_raw(fn):
    lines = open(fn).read().splitlines()
    s = int(re.search(r's=(\d+)', lines[0])[1])
    x = lines[1].split()
    A = [['0'] * s for _ in range(s)]
    q = 0
    for i in range(s):
        for j in range(i):
            A[i][j] = x[q]; q += 1
    return A, x[q:q + s], x[q + s:q + 2 * s], x[q + 2 * s:q + 3 * s]


def raw(files, p, tol):
    import mpmath
    for fn in files:
        A, c, d, b = read_raw(fn)
        F = L.MP(dps=30, tol=tol)
        r = L.analyze(F, A, c, d, b, p, verbose=False)
        kept = [g[0] for g in F.gaps if g[0] is not None]; dropped = [g[1] for g in F.gaps if g[1] is not None]
        print(line(os.path.basename(fn) + ' [N]', p, r) + f" | sv kept >= {mpmath.nstr(min(kept), 2)}, dropped <= "
              f"{mpmath.nstr(max(dropped), 2) if dropped else None} | d={r['d'][:p+1]} dh={r['dh'][:p+1]}", flush=True)


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'raw':      # raw p tol files...
        raw(sys.argv[4:], int(sys.argv[2]), float(sys.argv[3]))
        sys.exit()
    if m == 'combo':    # combo p ntrials
        combo(int(sys.argv[2]), int(sys.argv[3]))
        sys.exit()
    if m == 'known':
        known()
    elif m == 'rkq':
        rkq()
    else:
        built(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
