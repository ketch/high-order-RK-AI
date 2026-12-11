"""Backward search from small killable spaces.
usage: python3 backkill.py KMIN KMAX NSTEPS SEED P OUT.log
Pool: spaces W (no monomial, b >= 2) whose closure mod P is full (killable in the model of [G14] 3.1).
Start: chain spaces with small x and random spaces with x = 1, 2 that are killable.
Step: take W from the pool (biased to large x), a node c in -3..7 and a type:
  L: y with Jy and (t-c)y in Q_1(W);  B: y with (t-c)y in Q_1(W);  E: y with (t-c)y - al*Jy in Q_1(W) (al random);
then W' = W + <y> (y random in that space, not in W). W' is tested: closure mod P, and Lemma I mod P if x >= 2b - 1.
Killable W' join the pool. Any W' with x >= 2b - 1 that is killable or fails Lemma I is rechecked at primes 31..113.
"""
import sys, random, time
from fractions import Fraction
from lemi import *
from run_fam import key_of, recheck, rand_poly, SHARP

def step_space(W, k, c, typ, al, rng):
    D = k + 1
    JW = [J_q(w) for w in W]; tW = [t_q(w) for w in W]
    Q1, _ = rref_q(W + JW + tW)
    ann = null_q(Q1, D)
    conds = []
    for a in ann:
        if typ in ('L', 'B'):
            conds.append([a[m + 1] - c * a[m] for m in range(k)])
        if typ == 'L':
            conds.append([a[m + 1] / (m + 2) for m in range(k)])
        if typ == 'E':
            conds.append([a[m + 1] - c * a[m] - al * a[m + 1] / (m + 2) for m in range(k)])
    Y = null_q(conds, k) if conds else [[Fraction(int(i == j)) for i in range(k)] for j in range(k)]
    xW = rank_q(W)
    if len(Y) <= xW: return None
    for _ in range(4):
        y = [Fraction(0)] * k
        for v in Y: y = [u + rng.randint(-3, 3) * w for u, w in zip(y, v)]
        yv = integerize(y) + [0]
        if rank_q(W + [yv]) == xW + 1: return W + [yv]
    return None

def main():
    kmin, kmax, nsteps, seed, P, outfn = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    rng = random.Random(seed)
    out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    log('# backkill k=%d..%d steps=%d seed=%d P=%d' % (kmin, kmax, nsteps, seed, P))
    t0 = time.time()
    pool = []; seen = set(); stats = {}
    def consider(W, desc, k):
        key = key_of(W)
        if key in seen: return
        seen.add(key)
        inv = invariants_q(W)
        x, b = inv['x'], inv['b']
        if inv['mono'] or b < 2: return
        ms = good_prime(W, inv, P)
        if ms is None: return
        cl, clW, dims = ms.closure()
        kill = (cl == x + b)
        st = stats.setdefault((b, 'x>=2b-1' if x >= 2 * b - 1 else 'x<2b-1'), dict(n=0, kill=0, fail=0, maxN=0))
        st['n'] += 1; st['kill'] += kill
        if kill: pool.append((W, desc, k, x, b))
        if x >= 2 * b - 1:
            ok, tot, rk, lv = ms.lemmaI()
            st['maxN'] = max(st['maxN'], tot)
            if not ok: st['fail'] += 1
            if kill or not ok:
                log('EXCEPTION k=%d x=%d b=%d HJ=%d %s LemI=%s sumN=%d rk=%d closure=%s basis=%s' % (k, x, b, inv['HJ'], desc, ok, tot, rk, (cl, dims), W))
                log('  recheck: ' + recheck(W, inv))
            elif tot >= 3:
                log('rich k=%d x=%d b=%d HJ=%d %s sumN=%d rk=%d nodes=%s closure=%d' % (k, x, b, inv['HJ'], desc, tot, rk, sorted(lv), cl))
        elif kill and x == 2 * b - 2:
            log('sharp-killable k=%d x=%d b=%d %s closure dims=%s' % (k, x, b, desc, dims))
    # seeds
    for k0, ch in SHARP:
        for kk in range(k0, min(k0 + 2, kmax) + 1):
            if kk < kmin: continue
            consider(chain_space(kk, ch), 'chain%s' % ch, kk)
    for _ in range(300):
        k = rng.randint(kmin, kmax)
        nb = rng.choice([1, 2])
        W = [rand_poly(k - 1, rng, rng.choice([2, 3])) + [0] for _ in range(nb)]
        if rank_q(W) < nb: continue
        consider(W, 'rand%d' % nb, k)
    log('# initial pool %d killable spaces' % len(pool))
    for it in range(nsteps):
        if not pool: break
        # bias toward large x
        cand = rng.sample(pool, min(4, len(pool)))
        W, desc, k, x, b = max(cand, key=lambda r: r[3] - r[4])
        c = rng.randint(-3, 7); typ = rng.choice(['L', 'B', 'E']); al = Fraction(rng.choice([-2, -1, 1, 2, 3]), rng.choice([1, 2]))
        W2 = step_space(W, k, c, typ, al, rng)
        if W2 is None: continue
        consider(W2, desc + '|%s%d' % (typ, c) + ('a%s' % al if typ == 'E' else ''), k)
    log('# %d distinct spaces, pool %d, %.0f s' % (len(seen), len(pool), time.time() - t0))
    for kk in sorted(stats):
        st = stats[kk]
        log('# b=%d %s: n=%d killable=%d LemmaI fails=%d max sum dim N_c=%d' % (kk[0], kk[1], st['n'], st['kill'], st['fail'], st['maxN']))

if __name__ == '__main__':
    main()
