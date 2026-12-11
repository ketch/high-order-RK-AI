"""Rank profiles r(j,k) and window bound W of gamma_beta = beta e beta^(-1) on caterpillars, modulo a prime.

usage: python3 profiles_mod.py p kind nsamples seed prime
kind: generic | S1 (= H, D(1)) | S2 | S3 | ... | zero
S_n: k beta(t_{C^(k-1) A w}) + beta(t_{C^k w}) = 0 for 1 <= k <= n and |w| + 1 + k <= p - 1 (relations of order
<= p-1 on beta; beta(.) = 0).  beta lives on caterpillars of order 2..p-1 (beta on order p cancels).
"""
import sys, random
import cat
from cat import Fp


def setup(p, kind, rng):
    coords = []
    for n in range(1, p - 1):           # words of length 1..p-2 ending in A: trees of order 2..p-1
        coords += [cat.word_tree(w) for w in cat.cat_words(n)]
    idx = {t: i for i, t in enumerate(coords)}
    rels = []
    if kind.startswith("S"):
        nmax = int(kind[1:])
        for k in range(1, nmax + 1):
            for m in range(0, p):        # v = t_w, |v| = m + 1 (w of length m, ending in A, or '')
                if m + 1 + k > p - 1:
                    continue
                for w in cat.cat_words(m):
                    row = [0] * len(coords)
                    t1 = cat.word_tree("C" * (k - 1) + "A" + w)
                    t2 = cat.word_tree("C" * k + w)
                    row[idx[t1]] += k
                    row[idx[t2]] += 1
                    rels.append(row)
    if kind == "zero":
        basis = []
    else:
        basis = cat.kernel_mod(rels, len(coords)) if rels else [
            [1 if i == j else 0 for i in range(len(coords))] for j in range(len(coords))]
    coef = [rng.randrange(Fp.P) for _ in basis]
    vals = [sum(c * b[i] for c, b in zip(coef, basis)) % Fp.P for i in range(len(coords))]
    return coords, vals, len(basis)


def gamma_of(p, coords, vals, rng, order_p_random=True):
    trees = cat.caterpillars(p)
    beta = {t: Fp(0) for t in trees}
    for t, v in zip(coords, vals):
        beta[t] = Fp(v)
    if order_p_random:                  # beta on order p must cancel; random values there as a control
        for t in trees:
            if cat.order(t) == p:
                beta[t] = Fp(rng.randrange(Fp.P))
    return cat.conjugate(beta, trees, Fp(1))


def run(p, kind, ns, seed, prime, verbose=True):
    Fp.P = prime
    rng = random.Random(seed)
    results = []
    for s in range(ns):
        coords, vals, dim = setup(p, kind, rng)
        g = gamma_of(p, coords, vals, rng)
        g2 = gamma_of(p, coords, vals, rng)  # different random order-p beta
        assert all(g[t] == g2[t] for t in g), "beta on order p does not cancel"
        gw = lambda w: g[cat.word_tree(w)].v

        def rank_fn(j, k, a, ap):
            M = cat.block(gw, j, k, a, ap)
            if not M or not M[0]:
                return 0
            return cat.rank_mod(M)
        prof = cat.profile(rank_fn, p)
        W, arg = cat.window_bound(rank_fn, p, detail=True)
        results.append((dim, prof, W, arg))
        if verbose:
            print("p=%d kind=%s sample=%d prime=%d seed=%d dim=%d W=%d (a,a',j,k)=%s" % (p, kind, s, prime, seed,
                                                                                    dim, W, arg))
            print("      k=" + "".join("%4d" % k for k in range(p)))
            for j in range(p):
                print("j=%d     " % j + "".join("%4d" % prof[(j, k)] for k in range(p - j)))
            sys.stdout.flush()
    return results


if __name__ == "__main__":
    p, kind, ns, seed, prime = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    res = run(p, kind, ns, seed, prime)
    profs = set(tuple(sorted(r[1].items())) for r in res)
    Ws = set(r[2] for r in res)
    print("distinct profiles: %d, W values: %s" % (len(profs), sorted(Ws)))
