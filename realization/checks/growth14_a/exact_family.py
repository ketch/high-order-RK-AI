"""exact_family.py (checker A of growth14): run the exact closure over Qbar (exact_closure.py) on every configuration of a chain
family of growth14 NOTES 3.2 with x > 2(b-1) (the ones that would violate H1 if killed), and on all configurations if ALL=1.
Usage: python3 -B exact_family.py k0 k1 nchmin nchmax JR LR XIS [ALL]      (XIS like 0,3,7,11)"""
import sys, itertools, ast, time
sys.path.insert(0, __import__('os').path.dirname(__file__))
import myclosure as MC, exact_closure as EC
k0, k1, nchmin, nchmax, JR, LR = map(int, sys.argv[1:7]); XI = ast.literal_eval('(' + sys.argv[7] + ',)')
ALL = len(sys.argv) > 8 and sys.argv[8] == '1'
F = MC.Field(0); seen = set(); stats = {}; t0 = time.time(); viol = []
for k in range(k0, k1 + 1):
    for nch in range(nchmin, nchmax + 1):
        for xis in itertools.combinations(XI, nch):
            for js in itertools.product(range(-JR, JR + 1), repeat=nch):
                if any(xi == 0 and j0 >= 0 for xi, j0 in zip(xis, js)): continue
                for Ls in itertools.product(range(LR), repeat=nch):
                    chains = list(zip(xis, js, Ls))
                    W, W1, D = MC.spaces(F, k, chains)
                    x, b = len(W), len(W1) - len(W)
                    if x < 1 or not 2 <= b <= 4: continue
                    if not ALL and x <= 2 * (b - 1): continue
                    key = (k, tuple(map(tuple, MC.echelon(F, W)[0])), tuple(map(tuple, MC.echelon(F, W1)[0])))
                    if key in seen: continue
                    seen.add(key)
                    res = EC.closure_exact(k, chains, verbose=False)
                    if res is None: continue
                    x, b, cd = res; kill = cd == x + b
                    st = stats.setdefault((b, x), [0, 0]); st[0] += 1; st[1] += kill
                    if kill: print(k, chains, 'x=%d b=%d KILLED over Qbar' % (x, b), '<-- x > 2 kappa' if x > 2 * (b - 1) else '', flush=True)
                    if kill and x > 2 * (b - 1): viol.append((k, chains))
print('time %.0f s; (b, x): [tested, killed]:' % (time.time() - t0), dict(sorted(stats.items())))
print('killed with x > 2 kappa:', viol)
