"""Lemma I in model+ ("Lemma I+") on the families where Lemma I fails (backchain, backsharp), mod P.
usage: python3 run_plus.py FAMILY KMIN KMAX NSPACES SEED P OUT.log
For spaces with b >= 2, x >= 2b - 1, no monomial: Lemma I (model 3.1) and Lemma I+ (model+), closure+;
a failure of Lemma I+ or a full closure+ is rechecked at primes 37, 43, 59, 61.
"""
import sys, random, time
from lemi import *
import run_fam as rf
from plus import PlusSpace

def main():
    fam, kmin, kmax, nsp, seed, P, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    rng = random.Random(seed); out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    seen = set(); st = {}; t0 = time.time(); done = 0; att = 0
    while done < nsp and att < 50 * nsp:
        att += 1
        k = rng.randint(kmin, kmax)
        if fam == 'backchain': cands = rf.gen_backchain(k, rng)
        else:
            k0, ch = rng.choice(rf.SHARP); kk = k0 + rng.randint(0, 2)
            cands = rf.gen_backward(kk, rng, start=chain_space(kk, ch), maxsteps=rng.randint(1, 3))
        for W, d in cands:
            key = rf.key_of(W)
            if key in seen: continue
            seen.add(key)
            inv = invariants_q(W); x, b = inv['x'], inv['b']
            if b < 2 or x < 2 * b - 1 or inv['mono']: continue
            ms = good_prime(W, inv, P)
            if ms is None: continue
            ok, tot, rk, lv = ms.lemmaI()
            ps = PlusSpace(W, P)
            okp, totp, rkp, Lp, Np = ps.lemmaI()
            clp, dimsp = ps.closure()
            done += 1
            s = st.setdefault(b, dict(n=0, failI=0, failIp=0, killp=0, both=0))
            s['n'] += 1; s['failI'] += (not ok); s['failIp'] += (not okp); s['killp'] += (clp == x + b); s['both'] += (not ok and not okp)
            line = 'k=%d x=%d b=%d HJ=%d wt=%d %s | I:%s(%d/%d) I+:%s(%d/%d) closure+=%d/%d %s' % (len(W[0]) - 1, x, b, inv['HJ'], inv['wt'], d,
                    'ok' if ok else 'FAIL', rk, tot, 'ok' if okp else 'FAIL', rkp, totp, clp, x + b, dimsp)
            log(line)
            if not okp or clp == x + b:
                rr = []
                for q in (37, 43, 59, 61):
                    try:
                        pq = PlusSpace(W, q); o2 = pq.lemmaI(); c2 = pq.closure()
                        rr.append('%d:%s cl+%d' % (q, 'ok' if o2[0] else 'FAIL', c2[0]))
                    except AssertionError:
                        rr.append('%d:bad' % q)
                log('  EXCEPTION+ basis=%s recheck %s' % (W, ' '.join(rr)))
    log('# %s: %d spaces with x >= 2b-1, %.0f s' % (fam, done, time.time() - t0))
    for b in sorted(st):
        s = st[b]
        log('# b=%d: n=%d Lemma I fails=%d Lemma I+ fails=%d both=%d closure+ full=%d' % (b, s['n'], s['failI'], s['failIp'], s['both'], s['killp']))

if __name__ == '__main__':
    main()
