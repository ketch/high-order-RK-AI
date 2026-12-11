"""verify_block.py: independent test (closure model of core.py, modulo a prime p, nodes given) that a space W
has a first block of 4 new stages followed by a down stage with W(4) != 0.
Construction: U given; P = Q_1(U)^perp (functionals on W1).  For each node c in NODES: K_c = L_c cap P,
N_c' = {f in E_c cap P : S f in R(K_c)}.  Then an ordering f_1..f_5 of a basis of P is formed and every stage
condition is tested with core.ModSpace.stage (f_i must be a stage functional at c_i with history in M_(i-1)).
usage: python3 -B verify_block.py WFILE UFILE p node1,node2,...   (files: JSON rows of coefficients of t^1..)"""
import sys, json, itertools
import numpy as np
from core import *

def main():
    Wrows = json.load(open(sys.argv[1])); Urows = json.load(open(sys.argv[2])); p = int(sys.argv[3])
    nodes = [int(a) % p for a in sys.argv[4].split(',')]
    S = Space(Wrows); ms = ModSpace(S, p)
    print('x', S.x, 'b', S.b, 'm', S.m, 'has_monomial', S.has_monomial(), 'good prime', ms.good)
    # coordinates of Q_1(U) in the RREF basis of W1 (exact), then modulo p
    D = S.D
    def co(u):
        u = pad([Fr(0)] + [Fr(a) for a in u], D)[:D]
        c = [u[j] for j in S.piv]
        assert all(sum(c[i] * S.B[i][k] for i in range(S.m)) == u[k] for k in range(D)), 'not in W1'
        return c
    Us = [[Fr(0)] + [Fr(a) for a in r] for r in Urows]
    Qgen = []
    for u in Us:
        for v in (pad(u, D), pad(J(u)[:D], D), pad(T(u)[:D], D)): Qgen.append(co(v[1:]))
    print('dim Q_1(U) =', rank_q(Qgen), ' dim U =', len(Us), ' U in W:', rank_q(S.W + [pad(u, D) for u in Us]) == S.x)
    Qp = np.array([[red(a, p) for a in r] for r in Qgen], dtype=np.int64)
    P = null_p(Qp, p, S.m)                         # functionals (columns) vanishing on Q
    print('dim P =', P.shape[1], ' rank R on P =', rank_p((ms.CW @ P) % p, p))
    blocks = {}
    for c in nodes:
        Kc = intersect_p(ms.L(c), P, p)
        if Kc.shape[1] == 0: continue
        Nn = ms.stage(c, Kc, relax_c=True)          # stage functionals with history in K_c (relax_c harmless: S l = 0)
        Nc = intersect_p(colspace_p(Nn[:ms.m] % p, p), P, p)
        blocks[c] = (Kc, Nc)
        print('node', c, 'dim K_c', Kc.shape[1], 'dim N_c cap P', Nc.shape[1])
    allN = np.hstack([b[1] for b in blocks.values()]) if blocks else np.zeros((ms.m, 0), dtype=np.int64)
    print('rank of sum of N_c cap P:', rank_p(allN, p))
    # ordering: all K's first (history 0), then the rest of each N_c (history in K_c); try all orders of the
    # five basis elements for: R injective on the first four, fifth a down stage
    basis = []
    for c, (Kc, Nc) in blocks.items():
        for j in range(Kc.shape[1]): basis.append((c, Kc[:, j], 0))
        ext = null_p(np.hstack([Kc, Nc]).T, p) if False else None
        # complement of K_c in N_c
        for j in range(Nc.shape[1]):
            M = np.hstack([Kc] + [b[1][:, None] for b in basis if b[0] == c and b[2] == 1] + [Nc[:, j:j + 1]])
            if rank_p(M, p) > rank_p(M[:, :-1], p): basis.append((c, Nc[:, j], 1))
    print('basis elements (node, level):', [(b[0], b[2]) for b in basis])
    found = 0
    for perm in itertools.permutations(range(len(basis))):
        if len(basis) != 5: break
        F = np.stack([basis[i][1] for i in perm], axis=1) % p
        ok = True
        for i in range(5):
            c = basis[perm[i]][0]; M = F[:, :i]
            Nn = ms.stage(c, M) if i else ms.stage(c, np.zeros((ms.m, 0), dtype=np.int64))
            V = colspace_p(Nn[:ms.m] % p, p)
            if rank_p(np.hstack([V, F[:, i:i + 1]]), p) != rank_p(V, p): ok = False; break
        if not ok: continue
        R4 = (ms.CW @ F[:, :4]) % p
        if rank_p(R4, p) != 4: continue
        if rank_p(np.hstack([R4, (ms.CW @ F[:, 4:5]) % p]), p) != 4: continue
        if rank_p(F, p) != 5: continue
        found += 1
        if found == 1: print('VALID: first block of 4 new stages + down stage, nodes', [basis[i][0] for i in perm])
    print('valid orderings found:', found)

if __name__ == '__main__':
    main()
