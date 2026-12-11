"""Targeted search for failures of Lemma I: random local search over spaces W = kernel in V_k of a set of functionals,
maximizing the size of level 2 (sum over c of dim N_c) among spaces with b >= 2, x >= 2b - 1 and no monomial.
usage: python3 climb.py KMIN KMAX NSTEPS SEED P OUT.log
Every distinct space visited with x >= 2b - 1 is tested for Lemma I mod P; failures are rechecked at primes 31..113.
"""
import sys, random, time
from fractions import Fraction
from lemi import *
from run_fam import key_of, recheck

def rand_func(k, rng):
    u = rng.random()
    if u < 0.55:
        return ('I', rng.randint(-2, 4), rng.randint(-3, 7))
    if u < 0.85:
        return ('I2', rng.randint(-2, 3), rng.randint(-3, 7), rng.randint(-2, 3), rng.randint(-3, 7), rng.choice([-2, -1, 1, 2, 3]))
    return ('coef', rng.randint(1, 3))

def realize(fd, k):
    if fd[0] == 'I': return I_func(fd[1], fd[2], k)
    if fd[0] == 'I2':
        a = I_func(fd[1], fd[2], k); b = I_func(fd[3], fd[4], k)
        return [u + fd[5] * v for u, v in zip(a, b)]
    return [Fraction(int(n == fd[1])) for n in range(1, k + 1)]

def evaluate(fs, k, P):
    W = space_from_functionals([realize(f, k) for f in fs], k)
    if not W: return None
    inv = invariants_q(W)
    if inv['mono'] or inv['b'] < 2: return None
    ms = good_prime(W, inv, P)
    if ms is None: return None
    ok, tot, rk, lv = ms.lemmaI()
    return W, inv, ok, tot, rk, lv, ms

def main():
    kmin, kmax, nsteps, seed, P, outfn = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    rng = random.Random(seed)
    out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    log('# climb k=%d..%d steps=%d seed=%d P=%d' % (kmin, kmax, nsteps, seed, P))
    seen = set(); stats = {}; t0 = time.time()
    cur = None; curscore = -1; k = None; stall = 0
    for step in range(nsteps):
        if cur is None or stall > 60:
            k = rng.randint(kmin, kmax)
            cur = [rand_func(k, rng) for _ in range(rng.randint(1, max(1, k // 3)))]
            curscore = -1; stall = 0
        new = list(cur)
        m = rng.random()
        if m < 0.35 or len(new) < 2: new.append(rand_func(k, rng))
        elif m < 0.6: new.pop(rng.randrange(len(new)))
        else: new[rng.randrange(len(new))] = rand_func(k, rng)
        r = evaluate(new, k, P)
        if r is None: stall += 1; continue
        W, inv, ok, tot, rk, lv, ms = r
        x, b = inv['x'], inv['b']
        valid = x >= 2 * b - 1
        key = key_of(W)
        if valid and key not in seen:
            seen.add(key)
            st = stats.setdefault(b, dict(n=0, fail=0, maxN=0, kill=0))
            st['n'] += 1; st['maxN'] = max(st['maxN'], tot)
            if not ok:
                st['fail'] += 1
                cl = ms.closure()
                log('FAIL k=%d x=%d b=%d HJ=%d funcs=%s sumN=%d rk=%d nodes=%s closure=%s' % (k, x, b, inv['HJ'], new, tot, rk, sorted(lv), cl))
                log('  recheck: ' + recheck(W, inv))
            elif tot >= x - 1:
                cl = ms.closure()
                if cl[0] == x + b: st['kill'] += 1
                log('BIG k=%d x=%d b=%d HJ=%d funcs=%s sumN=%d rk=%d nodes=%s closure=%s' % (k, x, b, inv['HJ'], new, tot, rk, sorted(lv), cl))
        # score: level-2 size, penalize invalid spaces mildly so the walk can pass through them
        score = tot + len(lv) - (0 if valid else 2)
        if score >= curscore:
            cur, curscore = new, score; stall = 0 if score > curscore else stall + 1
        else:
            stall += 1
    log('# %d distinct valid spaces, %.0f s' % (len(seen), time.time() - t0))
    for b in sorted(stats):
        log('# b=%d: n=%d LemmaI fails=%d max sum dim N_c=%d full closure=%d' % (b, stats[b]['n'], stats[b]['fail'], stats[b]['maxN'], stats[b]['kill']))

if __name__ == '__main__':
    main()
