"""chain_s1_test.py (check B of pair_bound): why is the first stage of a chain pair (env.State.chain(y, 2, H)) never rho-new?
For random plays (author's env, random feasible orders), at every state and every H with a feasible chain pair (fresh y),
record whether U_(H-2)(a) = 0 (then s1 cannot be rho-new at all: rho-new at j needs j <= H-2 and U_j(a) != 0), and, when
U_(H-2)(a) != 0, whether some psi in the full chain space (all psi allowed by Lemma A for this chain) gives a functional
psi o J that does not kill U_(H-2)(a).  Also the same question for single stages (chain(y, 1, H)) as a control: there
rho-new stages do occur.
usage: python3 -B chain_s1_test.py K SEED NPLAYS      (random plays)
       python3 -B chain_s1_test.py PLAY.json SEED STEP  (states of a stored play, every STEP-th position)"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../pair_bound'))
from env import State, P, compJ
from linalg import matmul
from collections import Counter
import json
c = Counter()
def states():
    if sys.argv[1].endswith('.json'):
        d = json.load(open(sys.argv[1])); K = int(d['k']); step = int(sys.argv[3])
        S = State(K, rng)
        for a in range(1, len(d['orders'])):
            if a % step == 0:
                yield S
            H0 = int(d['orders'][a])
            if S.add_stage(int(d['nodes'][a]), H0, np.array(d['NU'][a][:H0 + 1], dtype=np.int64), extend=False) is None:
                raise RuntimeError('replay failed')
    else:
        K, NP = int(sys.argv[1]), int(sys.argv[3])
        for play in range(NP):
            S = State(K, rng)
            while not S.done():
                yield S
                feas = [T for H in range(1, K + 1) for T in [S.chain(int(rng.integers(2, P)), 1, H)] if T is not None]
                S = feas[int(rng.integers(len(feas)))]
rng = np.random.default_rng(int(sys.argv[2]))
for S in states():
        K = S.k
        for m in (1, 2):
            for H in range(2, K - m + 2):
                y = int(rng.integers(2, P))
                V = S.chain_space(y, m, H)
                if V.shape[0] == 0:
                    continue
                if S.chain(y, m, H) is None:
                    continue
                U = S.U(H - 2)
                if U.shape[0] == 0:
                    c[(m, 'U_(H-2)(a) = 0')] += 1
                    continue
                # functionals of s1: psi o J^(m-1) on P_H; values on U_(H-2) (padded)
                vals = []
                for psi in V:
                    phi = compJ(psi, m - 1, H + 1)
                    Up = np.zeros((U.shape[0], H + 1), dtype=np.int64)
                    Up[:, :U.shape[1]] = U
                    vals.append(matmul(Up, phi[:, None].copy()).ravel())
                nz = any(np.any(v % P) for v in vals)
                c[(m, 'U_(H-2)(a) != 0', 'some s1 functional cuts it' if nz else 'every s1 functional kills it')] += 1
for k, v in sorted(c.items(), key=str):
    print(k, v)
