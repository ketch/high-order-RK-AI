"""fam_exact.py: Lemma I' tested EXACTLY (over Qbar, all nodes; exact_levels.py) on samples of check B's families.
usage: python3 -B fam_exact.py FAMILY KMIN KMAX NSPACES SEED BMAX OUT.log
Spaces with 2 <= b <= BMAX, x >= 2b - 1, no monomial (generators and seeds of ../checks/h1_b/run_fam.py).
Each line: invariants, exact level dimensions. Lines marked LEVEL3 have more than two levels; KILLED have closure x + b.
"""
import sys, os, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'checks', 'h1_b'))
import run_fam as RF
from lemi import invariants_q, chain_space
import exact_levels as EL

def main():
    fam, kmin, kmax, nsp, seed, bmax, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    rng = random.Random(seed); out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    log('# %s k=%d..%d n=%d seed=%d bmax=%d' % (fam, kmin, kmax, nsp, seed, bmax))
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
        else: raise SystemExit('unknown family')
        for W, d in cands:
            if not W: continue
            key = RF.key_of(W)
            if key in seen: continue
            seen.add(key)
            inv = invariants_q(W); x, b = inv['x'], inv['b']
            if b < 2 or b > bmax or x < 2 * b - 1 or inv['mono']: continue
            res = EL.levels(W, seed=seed + tested)
            tested += 1
            dims = res['dims']; cl = dims[-1] if dims else 0
            flag = ('LEVEL3 ' if len(dims) > 2 else '') + ('KILLED ' if cl == x + b else '')
            st = stats.setdefault(b, dict(n=0, lev3=0, kill=0, nontriv=0)); st['n'] += 1
            st['lev3'] += len(dims) > 2; st['kill'] += cl == x + b; st['nontriv'] += len(dims) >= 2
            log('%sk=%d x=%d b=%d HJ=%d wt=%d levels=%s rankW=%d %s | %s' % (flag, len(W[0]) - 1, x, b, inv['HJ'], inv['wt'], dims, res['rankW'], res['infos'], d))
            if flag: log('  basis=%s' % W)
    log('# tested %d spaces in %.0f s' % (tested, time.time() - t0))
    for b in sorted(stats):
        st = stats[b]
        log('# b=%d: n=%d, with a second level: %d, more than two levels: %d, killed: %d' % (b, st['n'], st['nontriv'], st['lev3'], st['kill']))

if __name__ == '__main__':
    main()
