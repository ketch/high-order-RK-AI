"""diag_blocks.py -- checker A: for random first blocks of 4 in two chain spaces of partial_b3_chain.log (where D Q_1(U) lies
in W for every block, rblocks.py), which necessary condition of h1_next Lemmas A/B for a following down stage fails?
Checks: deg U = deg W (Lemma A (iii)); ord U = ord W + 1 (Lemma B, subcase I); P := Q_1(U)^perp lies in S_2 (Lemma A (i)).
usage: python3 -B diag_blocks.py NSEQ SEED"""
import sys, json, ast, random
from fractions import Fraction as Fr
import mycl as L, blocks as B, rblocks as RB
from wstar import E
nseq, seed = int(sys.argv[1]), int(sys.argv[2]); rng = random.Random(seed)
def deg(p): return max(k for k in range(len(p)) if p[k] != 0)
def ordp(p): return min(k for k in range(len(p)) if p[k] != 0)
def degspace(V): return max(deg(v) for v in V)
def ordspace(V):
    Vb = L.span_basis([list(reversed(v)) for v in V], len(V[0]))      # rref from the top gives the lowest order
    return min(ordp(v) for v in L.span_basis(V, len(V[0])))
for want in ["[(5, 3, 1), (-2, 2, 3)]", "[(-1, 1, 1), (7, 2, 0)]"]:
    for line in open('../../h1_next/logs/partial_b3_chain.log'):
        if line.startswith('{') and json.loads(line)['desc'] == want: d = json.loads(line); break
    desc = ast.literal_eval(d['desc'])
    rows = L.nullspace([E(j, xi, d['k']) for (xi, j0, Ln) in desc for j in range(j0, j0 + Ln + 1)], d['k'])
    sp_ = L.Space(L.rows_to_polys(rows)); m, x = sp_.m, sp_.x
    lev, S2, _ = L.closure(sp_, random.Random(1), maxlev=2)
    print(want, 'x', x, 'b', sp_.b, 'deg W', degspace(sp_.Wv), 'ord W', ordspace(sp_.Wv), 'levels', lev, flush=True)
    for s in range(nseq):
        M = []
        while len(M) < 4:
            rat, gens, irr = RB.nodes_for(sp_, M, rng)
            opts = [(c, cand) for c in rat + gens for cand in [B.fparts(sp_, M, c)[0]]
                    if cand and L.rank([sp_.R(g) for g in M + cand], x) > len(M)]
            c, cand = rng.choice(opts)
            while True:
                co = [Fr(rng.choice([1, 2, 3, -1, -2, 5, 7])) for _ in cand]
                f = [sum(a * v[k] for a, v in zip(co, cand)) for k in range(m)]
                if L.rank([sp_.R(g) for g in M + [f]], x) == len(M) + 1: break
            M.append(f)
        U = B.kernel_on_W(sp_, M)
        spU = L.Space(U)
        Q = spU.B                                  # basis of Q_1(U) as polynomials (padded)
        Qc = [sp_.coords(q) for q in Q]            # coordinates in the basis of W1
        P = L.nullspace(Qc, m) if Qc else []       # functionals vanishing on Q  (Q^perp)
        # P vectors are value-vectors?  functional phi has phi(q) = sum coords(q)_i phi_i ; P = {phi: Qc phi = 0}
        inS2 = L.rank(S2 + P, m) == len(S2)
        print('  block: dim U', len(U), "b''", spU.b, 'deg U', degspace(U), 'ord U', ordspace(U), 'DQ in W', RB.DQ_in_W(sp_, U),
              'dim P', len(P), 'P in S_2:', inS2, flush=True)
