"""cmp_small.py (checker A): compare myclosure.py (own reformulation) with growth14/closure.py (original system) mod P on a
sample of chain configurations (k = 5..7).  python3 -B cmp_small.py P"""
import sys, itertools, random
P = int(sys.argv[1]); sys.argv = ['x', str(P)]
sys.path.insert(0, '../../growth14'); import closure as C, closure2 as C2
import myclosure as MC
F = MC.Field(P); rnd = random.Random(5); n = 0; bad = 0
confs = [(k, list(zip(xis, js, Ls))) for k in (5, 6, 7) for xis in [(3,), (3, 7), (0, 3), (0, 7)] for js in itertools.product(range(-2, 3), repeat=len(xis))
         for Ls in itertools.product(range(4), repeat=len(xis)) if not any(xi == 0 and j0 >= 0 for xi, j0 in zip(xis, js))]
for k, ch in rnd.sample(confs, 120):
    W, W1 = C2.config(k, ch, k + 1)
    if not W or not 2 <= len(W1) - len(W) <= 4 or C.has_monomial(W, k + 1): continue
    a = C.closure_dim(W, W1, k + 1, list(range(P)))
    Wm, W1m, D = MC.spaces(F, k, ch)
    b = MC.closure(F, Wm, W1m, D, list(range(P)))
    n += 1; bad += (a != b)
    if a != b: print('DIFF', k, ch, a, b)
print('compared', n, 'configurations, differences', bad)
