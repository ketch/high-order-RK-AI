"""Hankel rank profiles r(j,k) (j + k <= p-1) of gamma = beta*e*beta^(-1) on caterpillar words, for random
beta modulo a prime.  Usage:
  python3 profiles.py <p> <kind> <nsamples> [seed] [prime]
kind: generic | H | S2 | S3 | zero    (H = S1: D(1) relations on beta; Sn: D(1..n) relations on beta)
Prints every distinct profile found and how often.  [M]: ranks modulo the prime (2^61-1 by default).
"""
import sys, random
import catlib as L
from catlib import Mod


def nullspace_mod(rows, ncols):
    """Basis of the nullspace of a list of rows (lists of ints mod P)."""
    P = Mod.P
    M = [list(r) for r in rows]
    piv_cols = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] % P:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = pow(M[r][c], P - 2, P)
        M[r] = [x * iv % P for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % P:
                f = M[i][c]
                M[i] = [(a - f * b) % P for a, b in zip(M[i], M[r])]
        piv_cols.append(c)
        r += 1
    free = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = (-M[i][f]) % P
        basis.append(v)
    return basis


def sn_relations(p, n):
    """Linear relations D^k_beta(v) = k beta(C^(k-1) A w) + beta(C^k w) = 0 (beta(.) = 0), k <= n, on trees of
    order <= p-1 (v = t_w)."""
    rels = []
    for k in range(1, n + 1):
        for w in L.words(p - 2):
            if len(w) + 1 + k > p - 1:
                continue
            rel = {}
            t1 = L.word_tree('C' * (k - 1) + 'A' + w)
            t2 = L.word_tree('C' * k + w)
            rel[t1] = rel.get(t1, 0) + k
            rel[t2] = rel.get(t2, 0) + 1
            rels.append(rel)
    return rels


def sampler(p, kind, rng):
    unk = [t for n in range(2, p) for t in L.cats_of_order(n)]
    idx = {t: i for i, t in enumerate(unk)}
    if kind in ('generic', 'zero'):
        basis = None
    else:
        n = 1 if kind == 'H' else int(kind[1:])
        rels = sn_relations(p, n)
        rows = []
        for rel in rels:
            row = [0] * len(unk)
            for t, c in rel.items():
                if t in idx:
                    row[idx[t]] = (row[idx[t]] + c) % Mod.P
            rows.append(row)
        basis = nullspace_mod(rows, len(unk))

    def draw():
        beta = {t: Mod(0) for t in L.all_cats(p)}
        if kind == 'zero':
            return beta
        if basis is None:
            for t in unk:
                beta[t] = Mod(rng.randrange(Mod.P))
        else:
            coef = [rng.randrange(Mod.P) for _ in basis]
            for i, t in enumerate(unk):
                beta[t] = Mod(sum(c * b[i] for c, b in zip(coef, basis)))
        return beta
    dim = len(unk) if basis is None else len(basis)
    return draw, dim


def main():
    p = int(sys.argv[1]); kind = sys.argv[2]; ns = int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    if len(sys.argv) > 5:
        Mod.P = int(sys.argv[5])
    rng = random.Random(seed)
    draw, dim = sampler(p, kind, rng)
    print('p = %d, kind = %s, dim of beta space = %d, prime %d, samples %d, seed %d' % (p, kind, dim, Mod.P, ns, seed))
    seen = {}
    for _ in range(ns):
        beta = draw()
        g = L.conjugate(beta, p, one=Mod(1), zero=Mod(0))
        prof = L.profile(g, p, L.rank_mod)
        key = tuple(sorted(prof.items()))
        seen[key] = seen.get(key, 0) + 1
    for key, cnt in seen.items():
        print('profile found %d times:' % cnt)
        print(L.fmt_profile(dict(key), p))


if __name__ == '__main__':
    main()
