"""rblocks.py -- checker A: own exact replay of h1_next's T1(3) data (Section 3.2) on the b = 3, x >= 5 chain spaces of
partial_b3_chain.log that had a first block of length 4 (13 spaces, rebuilt from 'desc').
For each space: NSEQ random partial sequences of new stages ('cut' mode: at each step a random node among the nodes where a
stage functional that cuts W exists, and a random element of the candidate space), exactly over Q.  Nodes: the rational roots
of the special polynomial of the step (mycl.special_poly) and two random rational generic nodes; irrational special nodes
are reported and skipped.  For every block of length 4 (R injective on M_4, W(4) != 0) we test exactly
 (a) whether D Q_1(U) lies in W, U = W(4)    (necessary for a down stage, h1_next Lemma B)
 (b) whether a down stage exists at any of these nodes.
usage: python3 -B rblocks.py NSEQ SEED [maxspaces]"""
import sys, json, ast, random
from fractions import Fraction as Fr
import sympy as sp
import mycl as L, blocks as B
from wstar import E
from wss import dpoly

def nodes_for(sp_, M, rng):
    M0, M1, n = sp_.pencil(M)
    r, gen = L.generic_kernel_coeffs(M0, M1, n)
    D = L.special_poly(M0, M1, r, n, rng)
    rat, irr = [], []
    for F, mult in sp.factor_list(D.as_expr(), L.C)[1]:
        F = sp.Poly(F, L.C)
        if F.degree() == 1:
            c0 = -F.coeff_monomial(1) / F.coeff_monomial(L.C)
            rat.append(Fr(int(sp.fraction(c0)[0]), int(sp.fraction(c0)[1])))
        elif F.degree() > 1:
            irr.append(str(F.as_expr()))
    gens = [Fr(rng.randint(1000, 9000), rng.randint(7, 97)) for _ in range(2)]
    return rat, gens, irr

def in_span(basis, v, N):
    return L.rank(basis + [v], N) == L.rank(basis, N)

def DQ_in_W(sp_, U):
    N = sp_.N + 3
    W = [L.pad(w, N) for w in sp_.W]
    Wb = L.span_basis(W, N)
    for u in U:
        for p in (u, dpoly(u), L.tp(dpoly(u))):
            if not in_span(Wb, L.pad(p, N), N):
                return False
    return True

def main():
    nseq, seed = int(sys.argv[1]), int(sys.argv[2])
    maxsp = int(sys.argv[3]) if len(sys.argv) > 3 else 99
    rng = random.Random(seed)
    spaces = []
    for line in open('../../h1_next/logs/partial_b3_chain.log'):
        if not line.startswith('{'): continue
        d = json.loads(line)
        if d['b'] != 3 or d['x'] < 5 or 4 not in d['nblk'] or 'rows' in d: continue
        desc = ast.literal_eval(d['desc'])
        if any(t[0] == 'mix' for t in desc): continue
        rows = L.nullspace([E(j, xi, d['k']) for (xi, j0, Ln) in desc for j in range(j0, j0 + Ln + 1)], d['k'])
        spaces.append((d['desc'], rows))
    tot4 = totdq = totdown = 0
    for desc, rows in spaces[:maxsp]:
        sp_ = L.Space(L.rows_to_polys(rows))
        m, x = sp_.m, sp_.x
        Kb = L.nullspace(sp_.Rm, m)
        lens = []; n4 = dq = down = 0; irr_all = set()
        for s in range(nseq):
            M = []
            while len(M) < x:
                rat, gens, irr = nodes_for(sp_, M, rng)
                irr_all |= set(irr)
                opts = []
                for c in rat + gens:
                    cand, _ = B.fparts(sp_, M, c)
                    if cand and L.rank([sp_.R(g) for g in M + cand], x) > len(M):
                        opts.append((c, cand))
                if not opts: break
                c, cand = rng.choice(opts)
                while True:
                    co = [Fr(rng.choice([1, 2, 3, -1, -2, 5, 7])) for _ in cand]
                    f = [sum(a * v[k] for a, v in zip(co, cand)) for k in range(m)]
                    if L.rank([sp_.R(g) for g in M + [f]], x) == len(M) + 1: break
                M.append(f)
                if len(M) == 4:
                    n4 += 1
                    U = B.kernel_on_W(sp_, M)
                    okdq = DQ_in_W(sp_, U)
                    dq += okdq
                    rat5, gens5, irr5 = nodes_for(sp_, M, rng)
                    irr_all |= set(irr5)
                    MK = L.span_basis(M + Kb, m)
                    dn = []
                    for c5 in rat5 + gens5:
                        cand5, _ = B.fparts(sp_, M, c5)
                        if len(B.intersect(cand5, MK, m)) > len(B.intersect(cand5, M, m)):
                            dn.append(str(c5))
                    down += bool(dn)
                    print('   block of 4: nodes', [str(e) for e in []], 'dim U', len(U), 'DQ_1(U) in W:', okdq, 'down stage at', dn, flush=True)
            lens.append(len(M))
        tot4 += n4; totdq += dq; totdown += down
        print(desc, 'x', x, 'block lengths', lens, 'blocks of 4:', n4, 'with DQ in W:', dq, 'with a down stage:', down,
              'irrational special factors seen:', sorted(irr_all), flush=True)
    print('TOTAL blocks of 4:', tot4, 'with DQ_1(U) in W:', totdq, 'followed by a down stage:', totdown)

if __name__ == '__main__':
    main()
