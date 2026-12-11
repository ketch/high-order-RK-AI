"""Replay a stored warm-started play (res/wm*.json) modulo a second prime P2 (checker A of game_search2).

Uses copies of the author's env.py, linalg.py, transfer.py in which the prime 2147483579 was replaced by P2 (sed),
so that the opening is reduced at a degree-1 prime ideal above P2 and the moves of the stored log are replayed:
fresh nodes and layer nodes random, repeated nodes = node of the same stage, special nodes recomputed modulo P2.
The resulting system is then checked by the OWN modular verifier (verify_sys.verify_mod) modulo P2.
usage: python replay_p2.py WM.json seed tries
"""
import sys, json
import numpy as np
sys.path.insert(0, '.')
import env
from env import layer, jchain_distinct
from transfer import opening, to_state
from linalg import P as P2
sys.path.insert(0, '..')
from verify_sys import verify_mod


def main():
    W = json.load(open(sys.argv[1])); seed = int(sys.argv[2]); tries = int(sys.argv[3])
    print("P2 =", P2, "; play:", sys.argv[1], "k =", W['k'], "stages =", W['stages'], flush=True)
    k = W['k']
    rng = np.random.default_rng(seed)
    A, c, z, pt = opening('../regen/opening/op20.json')
    print("field point modulo P2 (k0, T0):", pt)
    S, h, d = to_state(A[:15, :15], c[:15], z[:15], k, rng)
    print("opening modulo P2: orders", S.h, "dims", S.dims(), flush=True)
    nodesP = W['nodes']
    for mv in W['log'][2:]:
        tag = mv[0]
        T = None
        for t in range(tries):
            if tag == 'chain':
                _, yP, m, H, Lc, kind = mv
                if kind == 'fresh':
                    cands = [int(rng.integers(2, P2))]
                elif kind == 'rep':
                    cands = [S.c[nodesP.index(yP)]]
                elif kind == 'spec':
                    cands = S.special_nodes(m, H)
                else:
                    raise RuntimeError(kind)
                for y in cands:
                    T = S.chain(y, m, H, Lc)
                    if T is not None:
                        break
            elif tag in ('layer', 'jchain'):
                _, xsP, m, H, Lc, kind = mv
                xs = [int(v) for v in rng.integers(2, P2, size=m)]
                T = (layer if tag == 'layer' else jchain_distinct)(S, xs, H)
            else:
                raise RuntimeError(tag)
            if T is not None:
                break
        if T is None:
            print("move failed modulo P2:", mv, flush=True)
            sys.exit(1)
        S = T
        print(f"  {mv[0]} {mv[2:]} -> {S.n} stages", flush=True)
    print("replayed:", S.n, "stages (stored play:", W['stages'], "); orders", S.h)
    A = [[int(x) for x in r] for r in S.A]; eta = [int(x) for x in S.eta]; cc = [int(x) for x in S.c]
    R = verify_mod(A, cc, eta, k, P2)
    print("RESULT P2:", P2, "stages", S.n, "dim E_k", R['dimE'][-1], "admissible", R['admissible'], "A eta = C eta", R['aeq'],
          "lower triangular", R['slt'])


if __name__ == "__main__":
    main()
