"""Depth-oriented version of the nonlinear construction (realization/nonlinear/PROOF.md; FINDINGS 55).

Instead of the stage-count-optimized move sequences of realization/nonlinear/build (dense_plans.json, sequences_*.jsonl)
this builds the plain pipeline of PROOF.md, Steps 3-5:
  * dense part: generations (q, K) with K <= 2q+1; each generation = q+1 evaluation stages of the dense output of the
    previous generation (order q), then the pipeline layers n = q+1, ..., h = K + r_K - 1, layer n having the stages
    i = f_(n-1)+1, ..., n with orders min(i, K) (game.py layer move (f_(n-1)+1, K, n - f_(n-1)));
  * endpoint (Theorem E, PROOF.md Step 5): n+1 evaluation nodes, second (linear, reflected) system = the plain pipeline
    with q = 0 up to e, I = 0.
New stages get g and m' of least level (nldepth.py). Everything modulo the prime P of game.py ([M]).

The generation schedule is a parameter: gens = [(1,1), (q2,K2), ...] with q_(i+1) = K_i + 1 and K_last = n-1.

Usage: python3 pipe.py P [P ...]          (default generations: doubling, K = min(2q+1, n-1))
"""
import sys, os, json, time, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nldepth  # patches NL.stage (level-aware choice of g and m')
from nldepth import BUILD, analyze
import numpy as np
import nl
from nl import NL, Fail, finish_dense, finish_second, endpoint, P, DT
import plans

ORIG_RUN = NL.run


def run(s, hist):
    for m in hist:
        if m[0] == 'V':                     # evaluation stage of order m[1] at a new random node
            while True:
                x = s.rnd.randrange(2, P)
                if x not in s.c:
                    break
            s.evaluation(x, m[1])
        elif m[0] == 'E':
            s.pair(m[1])
        else:
            s.layer(*m[:3], m[3] if len(m) > 3 else None)


NL.run = run


def r_(i):
    r = 0
    while r * (r + 1) // 2 < i:
        r += 1
    return r


def pipeline_moves(q, K):
    """layers n = q+1..h of PROOF.md Step 3 as game.py layer moves (o1, tau, w)."""
    h = K + r_(K) - 1
    f = q
    moves = []
    for n in range(q + 1, h + 1):
        w = n - f
        moves.append((f + 1, K, w))
        fn = max(q, min(K, sum(1 for i in range(1, K + 1) if i + r_(i) - 1 <= n)))
        f = fn
    return moves


LAYER = {'W': None, 'beam': 30, 'seed': 1, 'cache': {}}   # if W is set: fewest-layer sequences (layersearch.py), width <= W


def layer_moves(q, K, linear=False):
    key = '%d,%d,%d,%d' % (q, K, LAYER['W'], int(linear))
    if key in LAYER['cache']:                 # precomputed (e.g. by seqs.py in the fast modular mode)
        return [tuple(m) for m in LAYER['cache'][key]]
    import layersearch
    res = layersearch.search(q, K, LAYER['W'], linear, seed=LAYER['seed'], beam=LAYER['beam'])
    if res is None:
        raise Exception('layersearch found no sequence for %s' % ((q, K, LAYER['W'], linear),))
    return [tuple(m) for m in res[2]]


def gen_seq(q, K, pool):
    """moves of one generation: pool evaluations (order q), then the pipeline (or the fewest-layer sequence)."""
    mid = layer_moves(q, K) if LAYER['W'] else pipeline_moves(q, K)
    return [('V', q)] * pool + mid + [('F', K, 0, 0)]


def doubling_gens(n, mode='double'):
    """dense order n = K_last + 1. Returns [(1,1), (q,K), ...]. mode 'double': K = min(2q+1, n-1);
    'even': K = min(2q, n-1); 'top': the same number of generations as 'double', with the last generation as large as
    possible (K_last - q_last + 1 = (n-1) - (n-1-1)//2) and earlier ones doubling up to q_last - 1."""
    if n <= 1:
        return []
    gens = [(1, 1)]
    q = 2
    if mode == 'top':
        ql = (n - 1 - 1) // 2 + 1          # least q with 2q+1 >= n-1
        sub = doubling_gens(ql, 'double') if ql > 1 else [(1, 1)]
        gens = sub + ([(ql, n - 1)] if n - 1 >= ql else [])
        return gens
    while q <= n - 1:
        K = min(2 * q + 1, n - 1) if mode == 'double' else min(2 * q, n - 1) if mode == 'even' else n - 1
        gens.append((q, K))
        q = K + 1
    assert gens[-1][1] == n - 1 or n == 2, gens
    return gens


def first_part(gens, seed, cap=4000):
    s = NL(cap, seed)
    good = [0]
    for q, K in gens:
        s.spaces(q, K)
        if q == 1 and K == 1:
            seq = [('F', 1, 1, 0)]
        else:
            seq = gen_seq(q, K, q + 1)
        s.run(seq[:-1])
        assert seq[-1][0] == 'F'
        good = [0] + finish_dense(s, K, 0, False, 0)
    return s, good


def finish_second0(s, K, psi):
    """I = 0 case of nl.finish_second, but rho = particular solution + random combination of the rows of order K
    with functional 0 (PROOF.md Step 5: rho_s != 0 for all s for generic choices)."""
    nl.cut_down(s, K, np.zeros((0, K + 1), dtype=DT))
    G, R, _ = s.table(K)
    y = nl.solve_left(G, psi[:K + 1])
    N = nl.null(G.T.copy())
    if len(N):
        y = (y + nl.mulmod(nl.rndvec(s.rnd, len(N))[None, :], N)[0]) % P
    return nl.mulmod(y[None, :], R)[0]


def second_part(e, I=0, cap=4000):
    seq = (layer_moves(0, e, True) if LAYER['W'] else pipeline_moves(0, e)) if e else []

    def f(psi, seed, nodes):
        s = NL(cap, seed)
        s.linear = True
        s.q = -1
        s.UR = {j: nl.null(s.table(j)[0]) for j in range(0, e + 2)}
        s.UG = dict(s.UR)
        s.first_node = (1 - nodes[-1]) % P
        if e:
            s.run(seq)
            r = finish_second0(s, e, psi(2 * e + 3)) if I == 0 else finish_second(s, e, psi(2 * e + 3), I, 0)
        else:
            r = np.array([psi(1)[0]], dtype=DT)
        return s.matrix(), s.c, s.z, r, e
    return f


def method(p, gens=None, seeds=range(40), cap=None, n=None):
    cap = cap or int(max(200, 3 * p ** 1.5))
    n = (p - 1) // 2 if n is None else n
    e = p - n - 2
    assert 0 <= e <= n, (p, n, e)
    gens = doubling_gens(n) if gens is None else gens
    bad = {}
    for sd in seeds:
        try:
            s, good = first_part(gens, sd, cap) if n > 1 else (NL(cap, 0), [0])
            break
        except Fail as x:
            bad[str(x)] = bad.get(str(x), 0) + 1
    else:
        raise Exception(('first part', bad))
    bad = {}
    for sd in seeds:
        try:
            A, b, pp = endpoint(s, n, good, 0, second_part(e, 0, cap), sd)
            assert pp == p
            return A, b, dict(p=p, n=n, e=e, gens=gens, dense=s.n, stages=len(A), seed=sd)
        except Fail as x:
            bad[str(x)] = bad.get(str(x), 0) + 1
    raise Exception(('second part', bad))


if __name__ == '__main__':
    from series import series_order
    mode = os.environ.get('GENS', 'double')
    for p in map(int, sys.argv[1:]):
        t = time.time()
        n = (p - 1) // 2
        A, w, info = method(p, doubling_gens(n, mode))
        t1 = time.time()
        o = [series_order(A, w, p, sd) for sd in (1, 2)]
        res = analyze(A, w, p, list(range(p, p + 41)))
        res.update(info)
        res['series_order'] = o
        res['build_s'] = round(t1 - t, 1)
        print(json.dumps(res), flush=True)
