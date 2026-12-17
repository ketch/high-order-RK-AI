from right20 import *
D = load(); H0 = [mpf(t) for t in ('0.31','0.72','0.23','0.41','0.57')]
base = [(o, mpf(y), [mpf(t) for t in f]) for o, y, f in D['stages']]
S, W, _ = build(D, H0, stages=[])
for i, (o, y, nu) in enumerate(base):
    y = next((c for c in S.c if abs(c-y) < mpf(10)**-50), y)
    for dy in (0, mpf('0.013'), mpf('-0.21')):
        B, same = admissible(S, o, y+dy); U9 = S.U(9)
        # does a generic admissible functional cut U(o)?  (value on U(o) not identically zero)
        cut = max((abs(app(b[:o+1], u)) for b in B for u in S.U(o)), default=0)
        print("stage", i+16, "order", o, "node shift", mp.nstr(dy, 3), "dim", len(B), "same", same, "cuts U(o):", mp.nstr(cut, 3))
    S.stage(y, o, nu)
