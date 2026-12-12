"""ins_sample.py (check B of pair_bound, item 3): reproduce a sample of the author's insertion experiment and dump the
inserted systems, so that they can be analyzed with independent code (pair_data.py, built on check B of block_count's
blk_own.py).

Uses the author's construction code (pair_bound/insert.py: replay, chain pair by env.State.chain(y, 2, H), finish) only to
BUILD the systems; the analysis of the dumped systems is independent.  For each position a in POSITIONS and every feasible
H (fresh random node; with --earlier also the last six earlier nodes), the system is written as JSON (fields k, P, A, nodes,
eta, orders, NU) to OUTDIR/ins_PLAY_a{a}_H{H}_{tag}.json, with the inserted stage indices s1, s2.

usage: python3 -B ins_sample.py PLAY.json SEED OUTDIR "a1 a2 ..." [--earlier]
"""
import sys
import os
import json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../pair_bound'))
import insert            # noqa: E402  (also patches State._predecessors as in the author's runs)
from env import State, P  # noqa: E402


def dump(T, path, s1, s2, meta):
    d = dict(k=T.k, P=P, A=[[int(v) for v in row] for row in T.A], nodes=[int(v) % P for v in T.c],
             eta=[int(v) for v in T.eta], orders=[int(v) for v in T.h], NU=[[int(v) for v in row] for row in T.NU],
             inserted=[s1, s2], meta=meta)
    with open(path, 'x') as fh:
        json.dump(d, fh)


def main():
    path, seed, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    pos = [int(x) for x in sys.argv[4].split()]
    earlier = '--earlier' in sys.argv
    os.makedirs(outdir, exist_ok=True)
    d = json.load(open(path))
    K = int(d['k'])
    rng = np.random.default_rng(seed)
    S = State(K, rng)
    name = os.path.basename(path).replace('.json', '')
    cnt = 0
    for a in range(1, max(pos) + 1):
        if a in pos:
            ys = [('fresh', int(rng.integers(2, P)))]
            if earlier:
                ys += [('earlier', y) for y in list(dict.fromkeys(S.c[1:]))[-6:]]
            for H in range(K - 1, 1, -1):
                for tag, y in ys:
                    T = S.chain(y, 2, H)
                    if T is None:
                        continue
                    s1, s2 = T.n - 2, T.n - 1
                    T = insert.finish(T, d, a)
                    if T is None:
                        print(f'a={a} H={H} {tag}: finishing failed', flush=True)
                        continue
                    res, hh, nl = insert.analyze_pair(T, s1, s2)
                    out = os.path.join(outdir, f'ins_{name}_a{a}_H{H}_{tag}{"" if tag == "fresh" else y % 1000}.json')
                    dump(T, out, s1, s2, dict(play=name, a=a, H=H, node=tag, author_same_block=res, author_orders=hh,
                                              author_new_levels=nl))
                    cnt += 1
                    print(f'a={a} H={H} {tag}: orders {hh} author new levels {nl} same-block {res} -> {out}', flush=True)
        H0 = int(d['orders'][a])
        if S.add_stage(int(d['nodes'][a]), H0, np.array(d['NU'][a][:H0 + 1], dtype=np.int64), extend=False) is None:
            raise RuntimeError('replay failed')
    print('systems written:', cnt)


if __name__ == '__main__':
    main()
