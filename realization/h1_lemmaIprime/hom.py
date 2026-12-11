"""hom.py: test of condition (H) of NOTES.md modulo a prime: the subspaces R(N_c) of W* (c = nodes with L_c != 0) are
independent (their sum is direct).  Proposition 1 of NOTES.md: (H) implies S_3 = S_2 != W1*.
For each space: x, b, b' = dim(W+tW)-x, b'' = dim(W+JW)-x, nodes with (dim L_c, dim N_c, dim R(N_c)), sum of dim R(N_c),
dim of the sum, level dimensions.   usage: python3 -B hom.py FAMILY KMIN KMAX NSPACES SEED P XMODE OUT.log
XMODE: 'ge' (x >= 2b-1 only) or 'all' (x >= 2).
"""
import sys, os, random
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'checks', 'h1_b'))
import run_fam as RF
from lemi import *

def analyze(W, p):
    inv = invariants_q(W); ms = good_prime(W, inv, p)
    if ms is None: return None
    lv = ms.levels12()
    nodes = []; RN = []; tot = 0
    for c in sorted(lv):
        L, N = lv[c]
        RNc = colbasis_p((ms.MW @ N) % p, p) if N.shape[1] else np.zeros((ms.x, 0), dtype=np.int64)
        nodes.append((c, L.shape[1], N.shape[1], RNc.shape[1])); RN.append(RNc); tot += RNc.shape[1]
    rk = rank_p(np.hstack(RN), p) if RN and tot else 0
    cl, clW, dims = ms.closure()
    while len(dims) >= 2 and dims[-1] == dims[-2]: dims = dims[:-1]
    return dict(inv=inv, nodes=nodes, tot=tot, rk=rk, dims=dims, H=(rk == tot))

def gen(fam, k, rng):
    if fam == 'sparse': return [RF.gen_sparse(k, rng)]
    if fam == 'pointmix': return [RF.gen_pointmix(k, rng)]
    if fam == 'sparsepoly': return [RF.gen_sparsepoly(k, rng)]
    if fam == 'backchain': return RF.gen_backchain(k, rng)
    if fam == 'backward': return RF.gen_backward(k, rng)
    if fam == 'backsharp':
        k0, ch = rng.choice(RF.SHARP); kk = k0 + rng.randint(0, 2)
        return RF.gen_backward(kk, rng, start=chain_space(kk, ch), maxsteps=rng.randint(1, 3))
    raise SystemExit('unknown family')

def main():
    fam, kmin, kmax, nsp, seed, p, xmode, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7], sys.argv[8]
    rng = random.Random(seed); out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    log('# %s k=%d..%d n=%d seed=%d p=%d %s' % (fam, kmin, kmax, nsp, seed, p, xmode))
    seen = set(); tested = 0; attempts = 0; stats = {}
    while tested < nsp and attempts < 200 * nsp:
        attempts += 1
        for W, d in gen(fam, rng.randint(kmin, kmax), rng):
            if not W: continue
            key = RF.key_of(W)
            if key in seen: continue
            seen.add(key)
            inv = invariants_q(W); x, b = inv['x'], inv['b']
            if b < 2 or b > 6 or x < 2 or inv['mono'] or (xmode == 'ge' and x < 2 * b - 1): continue
            r = analyze(W, p)
            if r is None: continue
            tested += 1
            cls = 'x>=2b-1' if x >= 2 * b - 1 else 'x<2b-1'
            lev3 = len(r['dims']) > 2
            st = stats.setdefault((cls, b), {}); kk = ('H' if r['H'] else 'notH', 'lev3' if lev3 else 'stop2'); st[kk] = st.get(kk, 0) + 1
            flag = ''
            if r['H'] and lev3: flag = 'CONTRADICTS-PROP1 '
            if not r['H'] and x >= 2 * b - 1: flag += 'NOTH-ABOVE '
            log('%sk=%d x=%d b=%d wt=%d HJ=%d nodes(c,L,N,RN)=%s sumRN=%d rk=%d dims=%s | %s' % (flag, len(W[0]) - 1, x, b, inv['wt'], inv['HJ'], r['nodes'], r['tot'], r['rk'], r['dims'], d))
            if flag: log('  basis=%s' % W)
    log('# tested %d' % tested)
    for kk in sorted(stats): log('# %s b=%d: %s' % (kk[0], kk[1], sorted(stats[kk].items())))

if __name__ == '__main__':
    main()
