"""search.py (checker B; with "plus" as 4th argument also the closure of model+, see myclosure.py) of growth14): random search over several families of spaces W (given by row functionals R on V_k)
for spaces that can be killed in the model of myclosure.py, and in particular for x > 2 kappa = 2(b-1).
Families (type names in the log):
  chains   union of chains E(j0..j0+L, xi) at up to 3 nodes (ratios), optional low coefficient rows  (the growth14 family)
  pair     2 or 3 single functionals E(n, xi) or coef(i) from a dictionary, any combination of n, nodes
  mixed    chains at two nodes x, x' up to n-1, plus one or two mixed tops E(n,x) + beta E(n',x')   ([G10] (4.3) type)
  sparse   2-4 functionals, each a random combination of 2-3 dictionary functionals
  rand     1-4 random functionals (control)
  cut      a chain space (b = 2 or 3) cut by one or two random functionals
Kills with x > 2(b-1), and all kills with x = 2(b-1) >= 4, are rechecked modulo two more primes.
python3 search.py P seconds seed"""
import sys, random, time, collections
import numpy as np
import myclosure as mc

def gen(rng, P):
    typ = rng.choice(['chains', 'chains', 'pair', 'pair', 'mixed', 'mixed', 'sparse', 'rand', 'cut'])
    k = rng.randint(4, 11)
    nodes = [1] + rng.sample([2, 3, 5, 7, -1, -2, 4, 11, 13, (P + 1)//2], 3)
    def chain(xi, j0, L): return [('E', j, xi) for j in range(j0, j0 + L + 1)]
    spec = []
    if typ in ('chains', 'cut'):
        for xi in nodes[:rng.randint(1, 3)]:
            spec += chain(xi, rng.randint(-2, 3), rng.randint(0, 3))
        if rng.random() < 0.3: spec += [('c', i) for i in range(1, rng.randint(1, 3) + 1)]
        if typ == 'cut': spec += [('r',) for _ in range(rng.randint(1, 2))]
    elif typ == 'pair':
        for _ in range(rng.randint(2, 3)):
            if rng.random() < 0.15: spec.append(('c', rng.randint(1, k)))
            else: spec.append(('E', rng.randint(-2, 4), rng.choice(nodes)))
    elif typ == 'mixed':
        x1, x2 = nodes[0], nodes[1]; n = rng.randint(0, 3); j0 = rng.randint(-2, 1)
        if n >= j0:
            spec += chain(x1, j0, n - j0) + chain(x2, j0, n - j0)
        n1 = n + 1; n2 = n + 1 + rng.choice([0, 0, 1, -1])
        spec.append(('mix', n1, x1, n2, x2, rng.randint(1, P - 1)))
        if rng.random() < 0.3: spec.append(('mix', n1 + 1, x1, n2 + 1, x2, rng.randint(1, P - 1)))
        if rng.random() < 0.3: spec += [('E', rng.randint(-1, 3), nodes[2])]
    elif typ == 'sparse':
        for _ in range(rng.randint(2, 4)):
            terms = [(rng.randint(-2, 4), rng.choice(nodes), rng.randint(1, P - 1)) for _ in range(rng.randint(2, 3))]
            spec.append(('sum', tuple(terms)))
    else:
        spec = [('r',) for _ in range(rng.randint(1, 4))]
    seedR = rng.randint(0, 10**9)
    return typ, k, spec, seedR

def build(k, spec, seedR, P):
    r2 = random.Random(seedR); R = []
    for s in spec:
        if s[0] == 'E': R.append(mc.E(s[1], s[2] % P, k, P))
        elif s[0] == 'c':
            if s[1] <= k: R.append(mc.coef(s[1], k))
        elif s[0] == 'mix': R.append((mc.E(s[1], s[2] % P, k, P) + s[5]*mc.E(s[3], s[4] % P, k, P)) % P)
        elif s[0] == 'sum':
            v = np.zeros(k, dtype=np.int64)
            for n, xi, be in s[1]: v = (v + be*mc.E(n, xi % P, k, P)) % P
            R.append(v)
        elif s[0] == 'r': R.append(np.array([r2.randrange(P) for _ in range(k)], dtype=np.int64))
    return R

if __name__ == '__main__':
    P, secs, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    P2 = [q for q in (59, 101, 103, 131) if q != P][:2]
    rng = random.Random(seed); t0 = time.time()
    plus = len(sys.argv) > 4 and sys.argv[4] == 'plus'
    tested = collections.Counter(); kills = collections.Counter(); killsp = collections.Counter(); seen = set(); n = 0
    while time.time() - t0 < secs:
        typ, k, spec, sR = gen(rng, P)
        key = (k, tuple(spec), sR if any(s[0] == 'r' for s in spec) else 0)
        if key in seen: continue
        seen.add(key)
        R = build(k, spec, sR, P)
        if not R: continue
        M = mc.Model(P, k, R)
        if M.x == 0 or M.has_monomial(): continue
        n += 1
        tested[(typ, M.b, M.x)] += 1
        K, h = M.killed()
        if K and plus:
            Kp, hp = M.killed(plus=True)
            if Kp:
                killsp[(typ, M.b, M.x)] += 1
                if M.x >= M.b - 1:
                    res = [(q, Mq.x, Mq.b, Mq.killed(plus=True)[0]) for q in P2 for Mq in [mc.Model(q, k, build(k, spec, sR, q))]]
                    print('model+ kill with x >= kappa', typ, 'k=%d x=%d b=%d' % (k, M.x, M.b), spec, 'seedR=%d' % sR, 'rounds', hp, 'recheck', res, flush=True)
        if K:
            kills[(typ, M.b, M.x)] += 1
            if M.x > 2*(M.b - 1) or (M.x == 2*(M.b - 1) and M.x >= 4):
                res = []
                for q in P2:
                    Mq = mc.Model(q, k, build(k, spec, sR, q))
                    res.append((q, Mq.x, Mq.b, Mq.killed()[0]))
                tag = 'ABOVE-BOUND' if M.x > 2*(M.b - 1) else 'at-bound'
                print(tag, typ, 'k=%d x=%d b=%d' % (k, M.x, M.b), spec, 'seedR=%d' % sR, 'rounds', h, 'recheck', res, flush=True)
    print('tested spaces (no monomial, x >= 1):', n)
    print('type b x : killed / tested')
    for key in sorted(tested): print('  %-7s b=%d x=%d : %d / %d' % (key + (kills[key], tested[key])) + ('   model+: %d' % killsp[key] if plus else ''))
    best = collections.defaultdict(int); bt = collections.defaultdict(int)
    for (typ, b, x), v in kills.items(): best[b] = max(best[b], x)
    for (typ, b, x), v in tested.items(): bt[b] = max(bt[b], x)
    print('largest killed x by b:', dict(sorted(best.items())), ' largest tested x by b:', dict(sorted(bt.items())))
    if plus:
        bp = collections.defaultdict(int)
        for (typ, b, x), v in killsp.items(): bp[b] = max(bp[b], x)
        print('model+: largest killed x by b:', dict(sorted(bp.items())))
