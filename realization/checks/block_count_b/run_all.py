"""Run blk_own.analyze on a list of systems and summarize (check B of block_count). Fail fast on any error,
except for files listed as skipped with a reason (number fields)."""
import sys
import json
import glob
from collections import defaultdict
import blk_own
import la

ROOT = '../..'


def files_default():
    g = sorted(glob.glob(f'{ROOT}/game_search/res/*.json'))
    g = [f for f in g if 'policy' not in f and 'qnf' not in f and 'qr10' not in f and 'qr11' not in f]
    w = sorted(glob.glob(f'{ROOT}/constants_diag/res2/*.json'))
    return g + w


def main():
    mode = sys.argv[1]            # 'all' or list
    out = sys.argv[2]
    extra = sys.argv[3:]
    files = files_default() if mode == 'all' else extra
    fieldarg = None
    allres = []
    for f in files:
        r = blk_own.analyze(f, fieldarg)
        allres.append(r)
        print(f"{r['file']}: K={r['K']} n={r['n']} {r['field']} blocks={len(r['blocks'])} {r['secs']:.1f}s", flush=True)
    with open(out, 'x') as fh:
        json.dump(allres, fh, default=str)
    summarize(allres)


def summarize(allres):
    nb = 0
    maxq = defaultdict(int)
    exc_e, exc_X, rep, near = [], [], 0, []
    lemD_fail = []
    false1 = []    # q <= kappa + e (no pairs)
    e_less = 0
    for r in allres:
        for b in r['blocks']:
            nb += 1
            q, kap, e, eX, pr = b['q'], b['kappa'], b['e'], b['eX'], b['pairs']
            maxq[kap] = max(maxq[kap], q)
            if pr:
                rep += 1
            if q > kap + e + pr or q > kap + eX + pr:
                lemD_fail.append((r['file'], b))
            if q > kap + e:
                exc_e.append((r['file'], b['k'], kap, e, eX, q, pr, b['mult'], b['rankJ']))
            if q > kap + eX:
                exc_X.append((r['file'], b['k'], kap, eX, q, pr))
            if kap >= 2 and q >= 2 * kap - 1:
                near.append((r['file'], b['k'], kap, q))
            if e < eX:
                e_less += 1
    print(f"files: {len(allres)}; exact blocks: {nb}")
    print("largest q by kappa:", dict(sorted(maxq.items())))
    print(f"blocks with a repeated node among their new stages: {rep}")
    print(f"Lemma D violations (e exact or e = [X != 0]): {len(lemD_fail)}")
    print(f"blocks with q > kappa + e_exact: {len(exc_e)}: {exc_e}")
    print(f"blocks with q > kappa + [X(b) != 0]: {len(exc_X)}: {exc_X}")
    print(f"blocks with kappa >= 2 and q >= 2 kappa - 1: {len(near)} {near[:10]}")
    print(f"blocks with e_exact = 0 < [X(b) != 0] = 1: {e_less}")
    tot_rank = sum(b['rankJ'] for r in allres for b in r['blocks'])
    print(f"sum of rank J over all blocks: {tot_rank}")


if __name__ == '__main__':
    main()
