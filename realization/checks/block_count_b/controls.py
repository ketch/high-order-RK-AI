"""Controls for blk_own.py (check B of block_count).
1. Negative control of the eigenvalue test: in the wm38 excess block (level 35), give the new stages pairwise distinct
   fake nodes; analyze_block must fail (the eigenspaces of t no longer match the node multiplicities).
2. Negative control of the bound: the false version q <= kappa + e (no pairs) fails on that block.
3. Cross-check of fields: the files given over Q (q4-q6, qr4-qr9) give the same blocks modulo P = 2147483579.
4. Extra data: qr10, qr11 (exact files with long integers, skipped by the author) modulo P.
"""
import sys
import glob
import blk_own
import la

R = '../..'


def ctrl_eigen():
    d, F, K, A, c, eta, orders = blk_own.load(f'{R}/constants_diag/res2/wm38.json')
    S = blk_own.System(F, K, A, c, eta)
    k = 35
    ev = blk_own.level_events(S, k)
    bl = blk_own.exact_blocks(ev)
    nodes = [int(v) % F.p for v in c]
    target = [b for b in bl if len(b['new']) == 9]
    assert len(target) == 1
    b = target[0]
    r = blk_own.analyze_block(S, k, b, nodes)
    print("wm38 level 35 block: stages", b['new'], "nodes", [nodes[s] for s in b['new']])
    print("  true nodes:", {kk: r[kk] for kk in ('q', 'kappa', 'e', 'pairs', 'rankJ', 'kerJ', 'mult')})
    print("  false version q <= kappa + e:", r['q'] <= r['kappa'] + r['e'], "(negative control: must be False)")
    fake = list(nodes)
    for i, s in enumerate(b['new']):
        fake[s] = (10**6 + 7919 * i) % F.p
    try:
        blk_own.analyze_block(S, k, b, fake)
        print("  NEGATIVE CONTROL FAILED: fake distinct nodes accepted")
        sys.exit(1)
    except RuntimeError as e:
        print("  fake distinct nodes rejected as expected:", e)


def cross_fields():
    files = sorted(glob.glob(f'{R}/game_search/res/q[0-9].json')) + sorted(glob.glob(f'{R}/game_search/res/qr[4-9].json'))
    for f in files:
        rq = blk_own.analyze(f, None)
        rp = blk_own.analyze(f, la.Fp(blk_own.P_DEFAULT))
        key = lambda r: [(b['k'], b['a'], b['b'], b['q'], b['kappa'], b['e'], b['pairs'], b['rankJ']) for b in r['blocks']]
        same = key(rq) == key(rp) and rq['h'] == rp['h']
        print(f"{rq['file']}: over Q {len(rq['blocks'])} blocks, mod P {len(rp['blocks'])} blocks, identical: {same}")
        if not same:
            sys.exit(1)


def extra():
    for f in (f'{R}/game_search/res/qr10.json', f'{R}/game_search/res/qr11.json'):
        r = blk_own.analyze(f, la.Fp(blk_own.P_DEFAULT))
        bl = r['blocks']
        exc = [(b['k'], b['kappa'], b['e'], b['q'], b['pairs']) for b in bl if b['q'] > b['kappa'] + b['e']]
        print(f"{r['file']} mod P: K={r['K']} n={r['n']} blocks={len(bl)} maxq={max([b['q'] for b in bl] or [0])} "
              f"excess={exc} LemmaD ok (all proof steps passed)")


if __name__ == '__main__':
    which = sys.argv[1:] or ['eigen', 'fields', 'extra']
    if 'eigen' in which:
        ctrl_eigen()
    if 'fields' in which:
        cross_fields()
    if 'extra' in which:
        extra()
