"""Exact levels (own code xclos.py) on spaces of check B's families (generators of ../h1_b/run_fam.py).
usage: python3 -B fam_x.py FAMILY KMIN KMAX NSPACES SEED BMAX OUT.log [P]
The generation loop is the same as in ../../h1_lemmaIprime/fam_exact.py (same rng calls, deduplication and
filter: 2 <= b <= BMAX, x >= 2b - 1, no monomial), so with the same arguments the same spaces come out in
the same order; the levels can then be compared line by line with the note's logs.
Each line: invariants (mine; asserted equal to lemi.invariants_q), exact levels, rank on W, condition (H)
exactly, 'sing' if the level-1 system has a nonzero generic kernel (singular pencil), and if P is given the
levels modulo P with all nodes of F_P (pclos.py).
"""
import sys, os, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'h1_b'))
import run_fam as RF
from lemi import invariants_q, chain_space
import xclos, pclos

def gen_algchain(k, rng):
    """own family: chains of I_j at the two roots of an irreducible quadratic c^2 - a c - e (built over Q from
    the power-basis coordinates), optionally a rational chain and coefficient rows, then 0-2 backward steps
    (../h1_b/run_fam.backward_step)."""
    import sympy as sp
    from ctrl_alg import I_sym, rational_rows, c as CS
    while True:
        a = rng.randint(-3, 6); e = rng.randint(-5, 5)
        disc = a * a + 4 * e
        if disc < 0 or int(round(disc ** 0.5)) ** 2 != disc: break
    F = CS ** 2 - a * CS - e
    funcs = [I_sym(j, CS, k) for j0, L in [(rng.randint(-1, 3), rng.randint(0, 2))] for j in range(j0, j0 + L + 1)]
    rows = rational_rows(funcs, F)
    desc = 'alg[%s; ' % F
    if rng.random() < 0.5:
        xi, j0, L = rng.randint(1, 7), rng.randint(-1, 3), rng.randint(0, 2)
        for j in range(j0, j0 + L + 1):
            rows.append([sp.Rational(v) for v in I_sym(j, sp.Integer(xi), k)])
        desc += 'rat (%d,%d,%d); ' % (xi, j0, L)
    r = rng.choice([0, 0, 1])
    rows += [[int(n == l) for n in range(1, k + 1)] for l in range(1, r + 1)]
    desc += 'r%d]' % r
    from fractions import Fraction as Fr
    rows = [[Fr(int(sp.Rational(v).p), int(sp.Rational(v).q)) for v in row] for row in rows]
    N = xclos.kernel(rows, k)
    if not N: return []
    W = [RF.integerize(v) + [0] for v in N]
    out = [(W, desc)]
    for _ in range(rng.choice([0, 1, 2])):
        cnode = rng.choice([0, rng.randint(-3, 9)])
        typ = rng.choice(['L', 'B', 'B'])
        W2 = RF.backward_step(W, k, cnode, typ, rng)
        if W2 is None: break
        W = W2; desc += '|%s%d' % (typ, cnode); out.append((W, desc))
    return out

def main():
    fam, kmin, kmax, nsp, seed, bmax, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    P = int(sys.argv[8]) if len(sys.argv) > 8 else None
    rng = random.Random(seed); out = open(outfn, 'w')
    xrng = random.Random(1000 + seed)
    def log(s): out.write(s + '\n'); out.flush()
    log('# %s k=%d..%d n=%d seed=%d bmax=%d P=%s' % (fam, kmin, kmax, nsp, seed, bmax, P))
    seen = set(); tested = 0; attempts = 0; t0 = time.time(); stats = {}
    while tested < nsp and attempts < 200 * nsp:
        attempts += 1
        k = rng.randint(kmin, kmax)
        if fam == 'sparse': cands = [RF.gen_sparse(k, rng)]
        elif fam == 'pointmix': cands = [RF.gen_pointmix(k, rng)]
        elif fam == 'sparsepoly': cands = [RF.gen_sparsepoly(k, rng)]
        elif fam == 'backchain': cands = RF.gen_backchain(k, rng)
        elif fam == 'backward': cands = RF.gen_backward(k, rng)
        elif fam == 'backsharp':
            k0, ch = rng.choice(RF.SHARP); kk = k0 + rng.randint(0, 2)
            cands = RF.gen_backward(kk, rng, start=chain_space(kk, ch), maxsteps=rng.randint(1, 3))
        elif fam == 'algchain': cands = gen_algchain(k, rng)
        else: raise SystemExit('unknown family')
        for W, d in cands:
            if not W: continue
            key = RF.key_of(W)
            if key in seen: continue
            seen.add(key)
            inv = invariants_q(W); x, b = inv['x'], inv['b']
            if b < 2 or b > bmax or x < 2 * b - 1 or inv['mono']: continue
            ts = time.time()
            res, S, Sb = xclos.analyze(W, xrng)
            assert (res['x'], res['b'], res['mono'], res['HJ']) == (x, b, inv['mono'], inv['HJ']), 'invariants differ'
            tested += 1
            dims = res['dims']; cl = dims[-1] if dims else 0
            sing = res['gen1'] > 0
            flag = ('LEVEL3 ' if len(dims) > 2 else '') + ('KILLED ' if cl == x + b else '') + ('NOTH ' if not res.get('H', True) else '')
            st = stats.setdefault(b, dict(n=0, lev3=0, kill=0, nontriv=0, notH=0, sing=0))
            st['n'] += 1; st['lev3'] += len(dims) > 2; st['kill'] += cl == x + b; st['nontriv'] += len(dims) >= 2
            st['notH'] += not res.get('H', True); st['sing'] += sing
            pm = ''
            if P:
                r = pclos.closure_p(S, P)
                pm = ' p%d:%s' % (P, 'bad' if r is None else '%s' % (r[0],))
            nodes = [[f for f, dg, dk, gk in nd] for nd in res['nodes']]
            log('%sk=%d x=%d b=%d HJ=%d wt=%d levels=%s rankW=%d H=%s S2capK=%s sing=%d%s nodes=%s t=%.1fs | %s' % (
                flag, len(W[0]) - 1, x, b, inv['HJ'], inv['wt'], dims, res['rkW'], int(res.get('H', True)), res.get('dimS2capK'),
                sing, pm, nodes, time.time() - ts, d))
            if flag: log('  basis=%s' % [[int(a) for a in w] for w in W])
    log('# tested %d spaces in %.0f s' % (tested, time.time() - t0))
    for b in sorted(stats):
        st = stats[b]
        log('# b=%d: n=%d, with a second level: %d, more than two levels: %d, killed: %d, not (H): %d, singular pencil: %d' % (
            b, st['n'], st['nontriv'], st['lev3'], st['kill'], st['notH'], st['sing']))

if __name__ == '__main__':
    main()
