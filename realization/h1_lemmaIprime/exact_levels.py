"""exact_levels.py: levels S_1, S_2, ... of the closure of h1/NOTES.md Section 4, exactly over the algebraic closure of Q,
with ALL nodes c, for a space W given by an integer basis (rows = coefficients of t^1..t^(k+1), last entry 0).
W1 = Q_1(W). Linear algebra over Q with Fractions (check B's lemi.py helpers); the treatment of all nodes is that of
check A of growth14 (exact_closure.py: generic nodes by random rational c; special nodes = roots of the gcd of two random
r x r determinants of M(c), each irreducible factor handled in Q[c]/(factor)); its helper functions are imported.
usage: python3 -B exact_levels.py BASISFILE [BASISFILE ...]      or import and call levels(W)
"""
import sys, os, ast, random
from fractions import Fraction
import sympy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'checks', 'h1_b'))
sys.path.insert(0, os.path.join(HERE, '..', 'checks', 'growth14_a'))
import lemi
import exact_closure as EC
MC = EC.MC; FQ = EC.FQ

def build(W):
    """x, n, Ic, Jc, Tc: coordinates of w, Jw, tw (w in the basis of W) in a basis of W1 = Q_1(W)"""
    W = [[Fraction(a) for a in r] for r in W]
    x = lemi.rank_q(W); assert x == len(W)
    JW = [lemi.J_q(w) for w in W]; tW = [lemi.t_q(w) for w in W]
    B, piv = lemi.rref_q(W + JW + tW)
    n = len(B)
    co = lambda v: [v[p] for p in piv]
    for v in W + JW + tW:   # check the coordinates
        c = co(v); assert all(sum(c[i] * B[i][j] for i in range(n)) == v[j] for j in range(len(v)))
    return x, n, [co(w) for w in W], [co(w) for w in JW], [co(w) for w in tW]

def one_round(S, x, n, Ic, Jc, Tc, rnd):
    """new span after one round, and info on the nodes that contribute"""
    M0, M1 = EC.system(S, x, n, Jc, Tc, Ic); ncol = n + len(S)
    new = list(S); info = []
    for _ in range(n + 1):
        c = Fraction(rnd.randrange(-10**4, 10**4), rnd.randrange(1, 10**3))
        new += EC.fparts(FQ, EC.at(M0, M1, c), n)
    gen_dim = MC.rank(FQ, new) if new else 0
    if gen_dim > len(S): info.append(('generic', gen_dim - len(S)))
    cgen = Fraction(rnd.randrange(10**4, 2 * 10**4), 7)
    r1 = MC.rank(FQ, EC.at(M0, M1, cgen))
    if r1 > 0:
        dets = []
        for _ in range(2):
            U = [[rnd.randrange(-5, 6) for _ in range(len(M0))] for _ in range(r1)]
            V = [[rnd.randrange(-5, 6) for _ in range(r1)] for _ in range(ncol)]
            dets.append(EC.det_poly(M0, M1, U, V, r1))
        g = sympy.gcd(dets[0], dets[1]) if not dets[0].is_zero else dets[1]
        assert not g.is_zero, 'random determinant vanished identically'
        for fac, _ in sympy.factor_list(g)[1]:
            cf = [Fraction(int(sympy.fraction(v)[0]), int(sympy.fraction(v)[1])) for v in reversed(fac.all_coeffs())]
            if len(cf) == 2:
                c = -cf[0] / cf[1]; vs = EC.fparts(FQ, EC.at(M0, M1, c), n)
            else:
                EC.NF.q = cf; F = EC.FieldNF(); cK = EC.NF([0, 1])
                MK = [[EC.NF([a]) + cK * EC.NF([b]) for a, b in zip(r0, r1_)] for r0, r1_ in zip(M0, M1)]
                vs = []
                for v in EC.fparts(F, MK, n):
                    for e in range(len(cf) - 1):
                        vs.append([(vi.c[e] if e < len(vi.c) else Fraction(0)) for vi in v])
            before = MC.rank(FQ, new) if new else 0
            new += vs
            after = MC.rank(FQ, new) if new else 0
            if after > before: info.append((str(fac.as_expr()), after - before))
    R = MC.echelon(FQ, new)[0] if new else []
    return R, info

def levels(W, seed=1, maxrounds=12, verbose=False):
    x, n, Ic, Jc, Tc = build(W)
    rnd = random.Random(seed); S = []; dims = []; infos = []
    for r in range(maxrounds):
        R, info = one_round(S, x, n, Ic, Jc, Tc, rnd)
        if verbose: print('  round', r + 1, 'dim', len(R), info, flush=True)
        if len(R) == len(S): break
        dims.append(len(R)); infos.append(info); S = R
    rkW = MC.rank(FQ, [[sum(a * b for a, b in zip(f, w)) for w in Ic] for f in S]) if S else 0
    return dict(x=x, b=n - x, dims=dims, infos=infos, rankW=rkW, S=S)

if __name__ == '__main__':
    for fn in sys.argv[1:]:
        W = ast.literal_eval(open(fn).read())
        inv = lemi.invariants_q(W)
        res = levels(W, verbose=True)
        x, b = res['x'], res['b']
        print('%s: k=%d x=%d b=%d mono=%s HJ=%s dim(W+tW)-x=%d | exact levels over Qbar: %s closure %d of %d, rank on W %d of %d | %s' % (
            os.path.basename(fn), len(W[0]) - 1, x, b, inv['mono'], inv['HJ'], inv['wt'], res['dims'], res['dims'][-1] if res['dims'] else 0,
            x + b, res['rankW'], x, 'x>=2b-1' if x >= 2 * b - 1 else 'x<2b-1'), flush=True)
