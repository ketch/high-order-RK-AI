"""Rebuild the opening of lem:opening (d_4 = 3, 8 stages at k = 4) with a special-node chain move."""
import sys
import numpy as np
from env import State, verify, P

k = int(sys.argv[1]) if len(sys.argv) > 1 else 4
rng = np.random.default_rng(1)
S = State(k, rng)
S = S.chain(int(rng.integers(2, P)), 1, 1); print("after stage 2: orders", S.h, "dims", S.dims())
S = S.chain(int(rng.integers(2, P)), 1, 2); print("after stage 3: orders", S.h, "dims", S.dims())
sp = S.special_nodes(2, 3); print("special nodes for (m=2, H=3):", sp)
T = S.chain(sp[0], 2, 3); print("after chain: orders", T.h, "dims", T.dims(), "nodes repeated:", T.n - len(set(T.c)))
while not T.done():
    best = None
    for H in range(k, 0, -1):
        U = T.chain(int(rng.integers(2, P)), 1, H)
        if U is not None:
            best = U; break
    T = best
print("final stages", T.n, "orders", T.h, "d", T.d(), "verify", verify(T))
# generic control: fresh random node instead of the special one
U = S.chain(int(rng.integers(2, P)), 2, 3); print("generic node chain(2,3):", None if U is None else (U.h, U.dims()))
