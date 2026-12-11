"""chain_plus.py (checker B of growth14): the chain family of growth14 3.2 (chains E(j0..j0+L, xi) at 1-3 nonzero nodes,
optional coefficient rows c_1..c_r), closure in model 3.1 and in model+ (myclosure.py), modulo P.
Prints, per b, the largest killed x in each model with an example; kills with x >= 2(b-1) are rechecked modulo Q1, Q2.
python3 chain_plus.py P k0 k1 Lmax"""
import sys, itertools, collections
import myclosure as mc
P, k0, k1, Lmax = map(int, sys.argv[1:5]); Q = [59, 101]
NODES = (1, 2, 5)
best = {False: {}, True: {}}; ex = {False: {}, True: {}}; tested = collections.Counter()
def R_of(k, chains, r, q): return [mc.E(j, xi % q, k, q) for xi, j0, L in chains for j in range(j0, j0 + L + 1)] + [mc.coef(i, k) for i in range(1, r + 1)]
for k in range(k0, k1 + 1):
    for nn in (1, 2, 3):
        for js in itertools.product(range(-1, 4), repeat=nn):
            for Ls in itertools.product(range(0, Lmax + 1), repeat=nn):
                for r in (0, 1, 2):
                    chains = list(zip(NODES[:nn], js, Ls))
                    R = R_of(k, chains, r, P)
                    if len(R) >= k: continue
                    M = mc.Model(P, k, R)
                    if M.x == 0 or M.has_monomial(): continue
                    tested[(M.b, M.x)] += 1
                    K = M.killed()[0]
                    Kp = M.killed(plus=True)[0] if K else False
                    for plus, kk in ((False, K), (True, Kp)):
                        if not kk: continue
                        if M.x >= 2*(M.b - 1):
                            rc = [mc.Model(q, k, R_of(k, chains, r, q)) for q in Q]
                            rc = [(q, Mq.x, Mq.b, Mq.killed(plus=plus)[0]) for q, Mq in zip(Q, rc)]
                            print('model%s kill x=%d b=%d k=%d chains=%s r=%d recheck=%s' % ('+' if plus else '3.1', M.x, M.b, k, chains, r, rc), flush=True)
                            if not all(t[3] and t[1] == M.x and t[2] == M.b for t in rc): continue
                        if M.x > best[plus].get(M.b, 0): best[plus][M.b] = M.x; ex[plus][M.b] = (k, chains, r)
print('tested (b, x):', dict(sorted(tested.items())))
for plus in (False, True):
    print('model %s: largest killed x by b (confirmed mod 59, 101 when x >= 2(b-1)):' % ('+' if plus else '3.1'), dict(sorted(best[plus].items())), ex[plus])
