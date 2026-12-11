"""Test Lemma I (and Theorem R's conclusion) on new families of spaces, modulo primes.
usage: python3 run_fam.py FAMILY KMIN KMAX NSPACES SEED P1 P2 OUT.log
FAMILY: sparse | sparsepoly | pointmix | backward | backsharp | mono
For every new space (deduplicated by its RREF over Q) with b >= 2 and x >= 2b - 2:
  exact x, b, monomial, H_J over Q; mod P1 and P2: Lemma I, sum dim N_c, rank on W, closure dim, nodes with L_c != 0.
Any failure of Lemma I with x >= 2b - 1 is rechecked at all primes 31..113 and printed with its basis.
Consistency (Theorem R): where Lemma I holds, closure must equal sum dim N_c (= dim S_2) and be < x + b.
"""
import sys, random, time
from fractions import Fraction
from lemi import *

def rand_poly(k, rng, nterms, lo=1):
    v = [0] * (k + 1)
    for pos in rng.sample(range(lo - 1, k), nterms):
        v[pos] = rng.choice([a for a in range(-4, 5) if a])
    return v

def gen_sparse(k, rng):
    """kernel of r sparse integer functionals whose supports cover t^1..t^k (so no zero column)"""
    x = rng.randint(max(2, (2 * k + 1) // 3 - 1), k - 1)
    r = k - x
    pos = list(range(k)); rng.shuffle(pos)
    funcs = [[0] * k for _ in range(r)]
    for i, q in enumerate(pos): funcs[i % r][q] = rng.choice([a for a in range(-4, 5) if a])
    for f in funcs:
        if rng.random() < 0.5: f[rng.randrange(k)] = rng.choice([a for a in range(-4, 5) if a])
    return space_from_functionals(funcs, k), 'r=%d' % r

def gen_sparsepoly(k, rng):
    """span of x sparse integer polynomials (2-3 terms) in V_k"""
    x = rng.randint(max(2, (2 * k + 1) // 3 - 1), k - 1)
    W = [rand_poly(k, rng, rng.choice([2, 2, 3])) for _ in range(x)]
    R, piv = rref_q(W)
    return [integerize(r) for r in R], 'x0=%d' % x

def gen_pointmix(k, rng):
    r = rng.randint(1, max(1, k // 3 + 1))
    funcs = []; desc = []
    for _ in range(r):
        nt = rng.choice([1, 2, 2, 3])
        f = [Fraction(0)] * k; d = []
        for _ in range(nt):
            xi = rng.randint(-3, 6); j = rng.randint(-2, 3); a = rng.choice([-3, -2, -1, 1, 2, 3])
            g = I_func(j, xi, k); f = [u + a * v for u, v in zip(f, g)]; d.append('%d*I%d(%d)' % (a, j, xi))
        funcs.append(f); desc.append('+'.join(d))
    return space_from_functionals(funcs, k), ';'.join(desc)

def annihilator_q(rows, D):
    return null_q(rows, D)  # vectors a with a . row = 0 for all rows

def backward_step(W, k, c, typ, rng):
    """y in V_k with (t-c)y in Q_1(W) (and Jy in Q_1(W) if typ == 'L'); returns W + <y> or None"""
    D = k + 1
    JW = [J_q(w) for w in W]; tW = [t_q(w) for w in W]
    Q1, _ = rref_q(W + JW + tW)
    ann = annihilator_q(Q1, D)
    # unknown y = (y_1..y_k), coordinates t^1..t^k; (t-c)y and Jy in coordinates t^1..t^(k+1)
    conds = []
    for a in ann:
        # a . ((t-c) y) = sum_m y_m (a[m+1] - c a[m])
        conds.append([a[m + 1] - c * a[m] for m in range(k)])
        if typ == 'L':
            conds.append([a[m + 1] / (m + 2) for m in range(k)])
    Y = null_q(conds, k) if conds else [[Fraction(int(i == j)) for i in range(k)] for j in range(k)]
    # random integer combination of Y, must lie outside W
    xW = rank_q(W)
    for _ in range(6):
        y = [Fraction(0)] * k
        for v in Y:
            a = rng.randint(-3, 3)
            y = [u + a * w for u, w in zip(y, v)]
        yv = integerize(y) + [0]
        if rank_q(W + [yv]) == xW + 1:
            return W + [yv]
    return None

def gen_backward(k, rng, start=None, maxsteps=None):
    """a list of spaces along one backward path"""
    if start is None:
        W = [rand_poly(k - 2, rng, rng.choice([2, 3])) + [0, 0] for _ in range(rng.choice([1, 1, 2]))]
        if rank_q(W) < len(W): return []
        W = [w[:k + 1] for w in W]
        if invariants_q(W)['mono']: return []
    else:
        W = start
    out = []; desc = []
    steps = maxsteps or k
    for _ in range(steps):
        c = rng.randint(-3, 6)
        nB = sum(1 for d in desc if d.startswith('B'))
        typ = 'B' if (nB < 3 and rng.random() < 0.35) else 'L'
        W2 = backward_step(W, k, c, typ, rng)
        if W2 is None: continue
        W = W2; desc.append('%s%d' % (typ, c))
        out.append((W, ','.join(desc)))
        if len(W) >= k - 1: break
    return out

SHARP = [(6, [(3, 2, 0), (7, 2, 0)]), (8, [(3, 2, 1), (7, 2, 1)]), (9, [(3, 2, 0), (7, 2, 0), (11, 2, 0)]),
         (12, [(3, 2, 1), (7, 2, 1), (11, 2, 1)]), (3, [(3, 2, 0)]), (4, [(1, 2, 1)]), (7, [(2, 2, 1), (5, 2, 1)]),
         (10, [(3, 2, 2), (7, 2, 2)]), (9, [(1, 2, 1), (4, 2, 1)])]

def gen_backchain(k, rng):
    """random chain space (1-3 chains at nodes 1..7, j0 in -1..3, L in 0..2, 0-2 coefficient rows),
    then 1-2 backward steps (L: Jy, (t-c)y in Q_1(W); B: (t-c)y in Q_1(W)) at a chain node, 0, or another node"""
    nch = rng.choice([1, 1, 2, 2, 3])
    xis = rng.sample(range(1, 8), nch)
    ch = [(xi, rng.randint(-1, 3), rng.randint(0, 2)) for xi in xis]
    r = rng.choice([0, 0, 1, 2])
    W = chain_space(k, ch, r)
    if not W: return []
    out = [(W, 'chain%s r%d' % (ch, r))]
    d = 'chain%s r%d' % (ch, r)
    for _ in range(rng.choice([1, 1, 2])):
        c = rng.choice(xis + [0, rng.randint(-3, 9)])
        typ = rng.choice(['L', 'B', 'B'])
        W2 = backward_step(W, k, c, typ, rng)
        if W2 is None: break
        W = W2; d += '|%s%d' % (typ, c)
        out.append((W, d))
    return out

def gen_mono(k, rng):
    """spaces that contain a monomial: sparse space plus a monomial"""
    W, d = gen_sparse(k, rng)
    a = rng.randint(1, k)
    e = [0] * (k + 1); e[a - 1] = 1
    if rank_q(W + [e]) > rank_q(W): W = W + [e]
    return W, d + ' +t^%d' % a

def key_of(W):
    R, piv = rref_q(W)
    return tuple(tuple(r) for r in R)

def test_space(W, P1, P2):
    inv = invariants_q(W)
    res = {}
    for p in (P1, P2):
        ms = good_prime(W, inv, p)
        if ms is None: res[p] = None; continue
        ok, tot, rk, lv = ms.lemmaI()
        cl, clW, dims = ms.closure()
        res[p] = dict(ok=ok, tot=tot, rk=rk, nodes=sorted(lv.keys()), cl=cl, clW=clW, dims=dims,
                      Lc=sum(L.shape[1] for L, N in lv.values()))
    return inv, res

def recheck(W, inv):
    out = []
    for p in PRIMES:
        ms = good_prime(W, inv, p)
        if ms is None: out.append('%d:bad' % p); continue
        ok, tot, rk, lv = ms.lemmaI()
        cl, clW, dims = ms.closure()
        out.append('%d:%s(%d/%d,cl%d)' % (p, 'ok' if ok else 'FAIL', rk, tot, cl))
    return ' '.join(out)

def main():
    fam, kmin, kmax, nsp, seed, P1, P2, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
    rng = random.Random(seed)
    out = open(outfn, 'w')
    seen = set(); stats = {}; t0 = time.time(); tested = 0; attempts = 0
    def log(s):
        out.write(s + '\n'); out.flush()
    log('# %s k=%d..%d n=%d seed=%d primes %d %d' % (fam, kmin, kmax, nsp, seed, P1, P2))
    while tested < nsp and attempts < 50 * nsp:
        attempts += 1
        k = rng.randint(kmin, kmax)
        if fam == 'sparse': cands = [gen_sparse(k, rng)]
        elif fam == 'pointmix': cands = [gen_pointmix(k, rng)]
        elif fam == 'sparsepoly': cands = [gen_sparsepoly(k, rng)]
        elif fam == 'backchain': cands = gen_backchain(k, rng)
        elif fam == 'mono': cands = [gen_mono(k, rng)]
        elif fam == 'backward': cands = gen_backward(k, rng)
        elif fam == 'backsharp':
            k0, ch = rng.choice(SHARP)
            kk = k0 + rng.randint(0, 2)
            k = kk
            W0 = chain_space(kk, ch)
            cands = gen_backward(kk, rng, start=W0, maxsteps=rng.randint(1, 3))
        for W, d in cands:
            if not W: continue
            kk = len(W[0]) - 1
            key = key_of(W)
            if key in seen: continue
            seen.add(key)
            inv = invariants_q(W)
            x, b = inv['x'], inv['b']
            if b < 2 or x < 2 * b - 2: continue
            if fam != 'mono' and inv['mono']: continue
            if fam == 'mono' and not inv['mono']: continue
            inv, res = test_space(W, P1, P2)
            tested += 1
            cls = 'x>=2b-1' if x >= 2 * b - 1 else 'x=2b-2'
            for p in (P1, P2):
                r = res[p]
                kk2 = (cls, b, p)
                st = stats.setdefault(kk2, dict(n=0, bad=0, fail=0, kill=0, incons=0, HJ=0, dsumbad=0, stop2=0, failwt=0))
                st['n'] += 1; st['HJ'] += inv['HJ']
                if r is None: st['bad'] += 1; continue
                if not r['ok']:
                    st['fail'] += 1
                    if inv['wt'] < b: st['failwt'] += 1
                if len(r['dims']) >= 2 and r['dims'][1] == r['cl']: st['stop2'] += 1
                if r['cl'] == x + b: st['kill'] += 1
                if r['ok'] and not (r['cl'] == r['tot'] and r['cl'] < x + b): st['incons'] += 1
            line = 'k=%d x=%d b=%d mono=%d HJ=%d wt=%d %s | ' % (kk, x, b, inv['mono'], inv['HJ'], inv['wt'], d)
            line += ' '.join('p%d:%s' % (p, 'bad' if res[p] is None else '%s sumN=%d rk=%d cl=%d/%d dims=%s nodes=%s' % (
                'ok' if res[p]['ok'] else 'FAIL', res[p]['tot'], res[p]['rk'], res[p]['cl'], x + b, res[p]['dims'], res[p]['nodes'])) for p in (P1, P2))
            log(line)
            anyfail = any(res[p] is not None and not res[p]['ok'] for p in (P1, P2))
            anykill = any(res[p] is not None and res[p]['cl'] == x + b for p in (P1, P2))
            if (x >= 2 * b - 1 and (anyfail or anykill)) or any(res[p] is not None and res[p]['ok'] and res[p]['cl'] != res[p]['tot'] for p in (P1, P2)):
                log('  EXCEPTION basis=%s' % W)
                log('  recheck: ' + recheck(W, inv))
    log('# tested %d spaces, %.0f s' % (tested, time.time() - t0))
    log('# stats (class, b, prime): n, bad prime, LemmaI fails, closure full, inconsistent with Theorem R, H_J holds')
    for kk2 in sorted(stats):
        st = stats[kk2]
        log('# %s b=%d p=%d: n=%d bad=%d fail=%d (with dim(W+tW)-x < b: %d) kill=%d incons=%d HJ=%d closure stops at S_2: %d' % (kk2[0], kk2[1], kk2[2], st['n'], st['bad'], st['fail'], st['failwt'], st['kill'], st['incons'], st['HJ'], st['stop2']))

if __name__ == '__main__':
    main()
