"""Are the nodes with L_c != 0 rational? (If not, a test modulo p with nodes in F_p can miss them.)
usage: python3 nodes_q.py FAMILY KMIN KMAX NSPACES SEED OUT.log
Regenerates spaces with the generators of run_fam.py (same seeds give the same spaces as there, up to the number taken)
and, for spaces with b >= 2, x >= 2b - 1, no monomial, computes over Q the polynomial
  g(c) = gcd of det(G_i (T - cR)|_Lambda) for three random integer b x x matrices G_i,
whose roots contain all c with L_c != 0, and factors it over Q. Prints the degrees of the irreducible factors
and whether each root is a true node (rank drop of the x x b pencil, checked exactly for rational roots).
"""
import sys, random
import sympy as sp
from fractions import Fraction
from lemi import *
import run_fam as rf

def pencil_q(W):
    D = len(W[0])
    JW = [J_q(w) for w in W]; tW = [t_q(w) for w in W]
    B, pv = rref_q(W + JW + tW)
    MW = [[w[j] for j in pv] for w in W]
    MJ = [[w[j] for j in pv] for w in JW]
    Mt = [[w[j] for j in pv] for w in tW]
    n = len(B)
    Lam = null_q(MJ, n)                       # list of b vectors
    A0 = [[sum(Mt[i][l] * lam[l] for l in range(n)) for lam in Lam] for i in range(len(W))]
    B0 = [[sum(MW[i][l] * lam[l] for l in range(n)) for lam in Lam] for i in range(len(W))]
    return sp.Matrix(A0), sp.Matrix(B0)

def node_poly(W, rng):
    A0, B0 = pencil_q(W)
    x, b = A0.shape
    c = sp.Symbol('c')
    g = None
    for _ in range(3):
        G = sp.Matrix([[rng.randint(-9, 9) for _ in range(x)] for _ in range(b)])
        d = sp.Poly(sp.expand((G * (A0 - c * B0)).det()), c)
        g = d if g is None else sp.gcd(g, d)
    return g, A0, B0, c

def main():
    fam, kmin, kmax, nsp, seed, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    rng = random.Random(seed); rng2 = random.Random(seed + 1000)
    out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    done = 0; seen = set(); nonrat = 0; att = 0
    while done < nsp and att < 50 * nsp:
        att += 1
        k = rng.randint(kmin, kmax)
        if fam == 'sparse': cands = [rf.gen_sparse(k, rng)]
        elif fam == 'sparsepoly': cands = [rf.gen_sparsepoly(k, rng)]
        elif fam == 'pointmix': cands = [rf.gen_pointmix(k, rng)]
        elif fam == 'backward': cands = rf.gen_backward(k, rng)
        elif fam == 'backchain': cands = rf.gen_backchain(k, rng)
        elif fam == 'backsharp':
            k0, ch = rng.choice(rf.SHARP); kk = k0 + rng.randint(0, 2)
            cands = rf.gen_backward(kk, rng, start=chain_space(kk, ch), maxsteps=rng.randint(1, 3))
        for W, d in cands:
            if not W: continue
            key = rf.key_of(W)
            if key in seen: continue
            seen.add(key)
            inv = invariants_q(W)
            x, b = inv['x'], inv['b']
            if b < 2 or x < 2 * b - 1 or inv['mono']: continue
            g, A0, B0, c = node_poly(W, rng2)
            facs = sp.factor_list(g.as_expr(), c)[1] if g.degree() > 0 else []
            degs = [(sp.Poly(f, c).degree(), m) for f, m in facs]
            true_nodes = []; irr = []
            for f, m in facs:
                P = sp.Poly(f, c)
                if P.degree() == 1:
                    r = -P.all_coeffs()[1] / P.all_coeffs()[0]
                    rk = (A0 - r * B0).rank()
                    if rk < b: true_nodes.append(str(r))
                else:
                    # a true node iff the pencil drops rank modulo f: test rank over Q(alpha) via sympy
                    al = sp.CRootOf(f, 0)
                    M = (A0 - c * B0)
                    # rank drop iff all b x b minors vanish at alpha iff gcd of minors divisible by f: test two random combos already done;
                    # check one more combination exactly
                    G = sp.Matrix([[rng2.randint(-9, 9) for _ in range(x)] for _ in range(b)])
                    d2 = sp.Poly(sp.expand((G * M).det()), c)
                    irr.append((P.degree(), sp.rem(d2, P).is_zero))
            if irr: nonrat += 1
            done += 1
            log('k=%d x=%d b=%d %s | deg g=%d factors(deg,mult)=%s rational nodes=%s irrational factors (deg, divides a 4th det)=%s' % (
                len(W[0]) - 1, x, b, d, g.degree(), degs, true_nodes, irr))
    log('# %s: %d spaces, %d with an irreducible factor of degree > 1 in g' % (fam, done, nonrat))

if __name__ == '__main__':
    main()
