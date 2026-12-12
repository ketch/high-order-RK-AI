"""Summary of exact-block lengths over many plays (uses blocks.analyze).

For every exact block at every level k <= K-2: kappa, q (new stages), X, phase (ascent = before the last alpha
of the level, beta = after the last alpha and before the last beta, descent = after the last beta).
Prints: per play the largest q - kappa, the number of blocks with q > kappa + 1 (violations of the unproved
rule of ../constants_diag "blkhalf"), q >= 2 kappa - 1 at kappa >= 2 ("near-maximal"), and per (kappa) the
largest q seen. Usage: python3 -B summ_blocks.py FILE...
"""
import sys
from collections import defaultdict
import blocks


def phase_of(r, b):
    ev = r['events']
    lastA = max((e[0] for e in ev if e[1] == 'A'), default=-1)
    lastB = max((e[0] for e in ev if e[1] == 'B'), default=-1)
    if b['start'] < lastA:
        return 'asc'
    if b['start'] < lastB:
        return 'beta'
    return 'desc'


def main(files):
    maxq = defaultdict(int)
    tot = defaultdict(int)
    allrows = []
    for f in files:
        try:
            d, res = blocks.analyze(f)
        except Exception as e:  # report and continue: some files are not analyzable (number fields)
            print(f"# {f}: SKIPPED ({e})")
            continue
        K = d['k']
        nb = nviol = nnear = 0
        worst = None
        nearlist = []
        for r in res:
            for b in r['exact']:
                kap, q = b['kappa'], b['q']
                ph = phase_of(r, b)
                nb += 1
                maxq[kap] = max(maxq[kap], q)
                tot[(ph, 'n')] += 1
                tot[(ph, 'q')] += q
                tot[(ph, 'kap')] += kap
                if q > kap + 1:
                    nviol += 1
                if kap >= 2 and q >= 2 * kap - 1:
                    nnear += 1
                    nearlist.append((r['k'], kap, q, ph))
                if worst is None or q - kap > worst[0]:
                    worst = (q - kap, r['k'], kap, q, ph)
                allrows.append((f, K, r['k'], r['g'], r['h'], kap, q, b['X'], ph))
        print(f"{f}: K={K} n={len(d['orders'])} blocks={nb} q>kappa+1: {nviol} near-max(q>=2kappa-1,kappa>=2): {nnear} "
              f"worst q-kappa={worst[0] if worst else None} at {worst[1:] if worst else ''}")
        if nearlist:
            print("    near-max blocks (k, kappa, q, phase):", nearlist[:20])
    print("# largest q per kappa over all plays:", dict(sorted(maxq.items())))
    for ph in ('asc', 'beta', 'desc'):
        n = tot[(ph, 'n')]
        if n:
            print(f"# phase {ph}: {n} blocks, mean q = {tot[(ph,'q')]/n:.2f}, mean kappa = {tot[(ph,'kap')]/n:.2f}")
    return allrows


if __name__ == '__main__':
    main(sys.argv[1:])
