"""Own test of the Laplace-functional family (Lap_lam(t^i) = i! lam^i), written from the coordinator's description only:
W = kernel in V_k of r Laplace functionals at distinct lam. Exact x, b, H_J over Q; Lemma I mod 41 and 53;
failures rechecked at 31..113. Also one backward B step from each space (as in run_fam's backchain)."""
import sys, itertools, random
from math import factorial
from lemi import *
from run_fam import backward_step, recheck
rng = random.Random(7)
out = open(sys.argv[1], 'w')
st = {}
lams = [1, 2, 3, -1, 4, 5, -2]
for k in range(5, 13):
    for r in (1, 2, 3):
        for S in itertools.combinations(lams, r):
            W0 = space_from_functionals([[factorial(i) * l ** i for i in range(1, k + 1)] for l in S], k)
            cands = [(W0, 'lap%s' % (S,))]
            for _ in range(2):
                c = rng.choice(list(S) + [0, rng.randint(-3, 6)])
                W2 = backward_step(W0, k, c, rng.choice(['L', 'B']), rng)
                if W2: cands.append((W2, 'lap%s|step%d' % (S, c)))
            for W, d in cands:
                inv = invariants_q(W); x, b = inv['x'], inv['b']
                if b < 2 or x < 2 * b - 1 or inv['mono']: continue
                res = []
                for p in (41, 53):
                    ms = good_prime(W, inv, p)
                    if ms is None: res.append(None); continue
                    ok, tot, rk, lv = ms.lemmaI(); res.append((ok, tot, rk))
                fail = any(r_ is not None and not r_[0] for r_ in res)
                key = (b, d.count('|') > 0, inv['HJ'])
                s = st.setdefault(key, [0, 0]); s[0] += 1; s[1] += fail
                out.write('k=%d x=%d b=%d HJ=%d wt=%d %s %s\n' % (k, x, b, inv['HJ'], inv['wt'], d, res))
                if fail: out.write('  recheck: %s\n' % recheck(W, inv))
for key in sorted(st):
    out.write('# b=%d after-step=%s HJ=%d: n=%d Lemma I fails=%d\n' % (key[0], key[1], key[2], st[key][0], st[key][1]))
