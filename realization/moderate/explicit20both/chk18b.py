from right20 import *
import random
D = load(); H0 = [mpf(t) for t in ('0.31','0.72','0.23','0.41','0.57')]; rng = random.Random(3)
base = [(o, mpf(y), [mpf(t) for t in f]) for o, y, f in D['stages']]
for trial in range(6):
    S, W, _ = build(D, H0, stages=[]); free18 = trial % 2 == 1; out = []
    for i, (o, y, nu) in enumerate(base):
        y = next((c for c in S.c if abs(c-y) < mpf(10)**-50), y)
        if i == 2 and free18: y = y + mpf(rng.uniform(-.3, .3))
        elif i != 2: y = y + mpf(rng.uniform(-.05, .05))
        else: y = S.c[15]
        B, same = admissible(S, o, y); a = [mpf(rng.uniform(-1, 1)) for _ in B]; nu = [mp.fsum(a[k]*B[k][d] for k in range(len(B))) for d in range(o+1)]
        try: S.stage(y, o, nu)
        except (AssertionError, ValueError) as e: out.append("fail %s" % repr(e)[:40]); break
        out.append((len(S.U(8)), len(S.U(9))))
    print("free 18' node" if free18 else "18' = 16' ", out)
