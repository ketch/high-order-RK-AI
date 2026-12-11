"""Fewest-layer sequences in the game of ../../nonlinear/build/game.py (polynomial spaces UR, UG; a layer (o1, tau, w)
adds w stages of orders min(o1+i, tau)). Only layers of kind 3 or kind 0 without own rows (beta = {}) are used, i.e.
layers whose stages need no rows of the same layer for g: in a build with least-level rows each such layer is one
level (to be confirmed by building). Breadth-first in the number of layers, width <= WMAX per layer; states with
componentwise larger-or-equal dimensions and at least as many stages are dropped.

Usage: python3 layersearch.py q K WMAX [linear]   (q = 0 with 'linear' for the second, linear part)
Prints the least number of layers found and the sequence; compares with the plain pipeline (K + r_K - 1 - q)."""
import sys, os, json, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'nonlinear', 'build'))
sys.dont_write_bytecode = True
from game import *
import game


def r_(i):
    r = 0
    while r * (r + 1) // 2 < i:
        r += 1
    return r


def initial(q, K, linear, rnd):
    """state at the start of a generation: pool of q+1 evaluations of order q (plus stage 1), as in pipe.py; for the
    linear part (q = 0): only stage 1."""
    UR = {}
    UG = {}
    if linear:
        for j in range(0, K + 1):
            UR[j] = null(np.array([[1] + [0] * j], dtype=DT))
            UG[j] = UR[j]
        return UR, UG, (0,)
    xs = [rnd.randrange(1, P) for _ in range(q + 1)]
    for j in range(max(q - 1, 0), K + 1):
        E = [[1] + [0] * j] + ([[pow(x, d, P) for d in range(j + 1)] for x in xs] if j <= q else [])
        UG[j] = null(np.array(E, dtype=DT))
        UR[j] = UG[j] if j >= q else np.zeros((0, j + 1), dtype=DT)
    return UR, UG, (0,) + tuple(xs)


def dims(U):
    return tuple(len(U[j]) for j in sorted(U))


def done(UR, UG, K):
    """front K: all functionals on P_K belong to rows of order K (UR[K] = 0) and no good-row gap below (UG[K-1] = 0),
    the conditions checked by nl.finish_dense / finish_second0 before the dense output or the row rho is formed"""
    return len(UR[K]) == 0 and (K - 1 not in UG or len(UG[K - 1]) == 0)


def search(q, K, WMAX, linear=False, seed=1, maxlayers=60, beam=int(os.environ.get('BEAM', '60'))):
    rnd = random.Random(seed)
    UR, UG, used = initial(q, K, linear, rnd)
    if done(UR, UG, K):
        return 0, 0, ()
    front = [(0, UR, UG, (), used)]
    for L in range(1, maxlayers + 1):
        new = []
        for c, UR, UG, h, used in front:
            lo = min([j for j in UG if len(UG[j])] + [K + 1])
            if lo > K:
                continue
            for o1 in range(max(lo, 1), min(K, lo + 3) + 1):
                if o1 - 1 not in UG:
                    continue
                for tau in range(o1, K + 1):
                    for w in range(tau - o1 + 1, WMAX + 1):
                        got = None
                        for xs, ps, o, v, beta, N, kind in solve_layer(UR, UG, o1, tau, w, rnd, False, None, used):
                            if beta and kind != 3:
                                continue
                            if any(x in used for x in xs) or len(set(xs)) < len(xs):
                                continue
                            psi = np.concatenate([arr1(rnd.randrange(P)),
                                                  mulmod(np.array([[rnd.randrange(P) for _ in range(len(N))]], dtype=DT), N)[0]])
                            F = [(o[i], functional(psi, ps[i + 1], o[i])) for i in range(w)]
                            R2, G2 = {}, {}
                            for U, V in ((UR, R2), (UG, G2)):
                                for j in U:
                                    fs = [f[:j + 1] for oo, f in F if oo >= j]
                                    V[j] = cut(U[j], fs) if fs else U[j]
                            got = (R2, G2, (o1, tau, w, kind), tuple(xs))
                            break
                        if got is None:
                            continue
                        R2, G2, m, xs = got
                        if sum(dims(G2)) + sum(dims(R2)) >= sum(dims(UG)) + sum(dims(UR)):
                            continue
                        new.append((c + w, R2, G2, h + (m,), used + xs))
        # finished?
        fin = [x for x in new if done(x[1], x[2], K)]
        if fin:
            best = min(fin, key=lambda x: x[0])
            return L, best[0], best[3]
        # prune: Pareto on (dims, stages)
        new.sort(key=lambda x: (sum(dims(x[2])) + sum(dims(x[1])), x[0]))
        kept = []
        for x in new:
            d = dims(x[1]) + dims(x[2])
            if any(all(a <= b for a, b in zip(dims(y[1]) + dims(y[2]), d)) and y[0] <= x[0] for y in kept):
                continue
            kept.append(x)
            if len(kept) >= beam:
                break
        front = kept
        if not front:
            return None
    return None


if __name__ == '__main__':
    q, K, WMAX = map(int, sys.argv[1:4])
    linear = len(sys.argv) > 4 and sys.argv[4] == 'linear'
    t = time.time()
    res = search(q, K, WMAX, linear)
    plain = K + r_(K) - 1 - q
    print(json.dumps(dict(q=q, K=K, WMAX=WMAX, linear=linear, layers=res and res[0], stages=res and res[1],
                          seq=res and res[2], plain_layers=plain, seconds=round(time.time() - t, 1))))
