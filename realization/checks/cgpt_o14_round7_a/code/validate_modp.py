"""Compare origeq.Model (own implementation) with lift.evaluate and paired.quantities modulo a prime.
Run inside the round-six environment (validate_modp.sh)."""
import random, sys
sys.path.insert(0, sys.argv[2])
from origeq import Model, ModP
import lift
from lift import ar, read, evaluate
from paired import quantities
p = 1009
ar.init(p)
M = Model(sys.argv[1], ModP(p))
val = lambda e: int(ar.coef(e.p, 0)) if e else 0
random.seed(1)
cnt = 0
# the three places of round6/iib/places.txt (trace zeros) and random points
pts = [(28, 586, 396, 179), (379, 317, 167, 77), (444, 50, 607, 425)] + \
      [tuple(random.randrange(2, p) for _ in range(4)) for _ in range(40)]
for k, X, D, c in pts:
    ar.set_ring(read([p - k, 1]))
    Xe, De, ce = (read([v]) for v in (X, D, c))
    try:
        st = M.state(k, X, D, c)
        mine_res = [r % p for r in st['res']]
        theirs = [val(r) for r in evaluate(Xe, De, ce)]
        assert mine_res == theirs, (mine_res, theirs)
        # tau from paired.quantities with the same f, z
        F = M.F
        f = st['f']; z = st['z']
        fe = [read([v % p]) for v in f]
        mem, t2 = quantities(fe, read([z % p]), 0)
        t1 = M.tau(f, z) % p
        assert t1 == val(t2), (t1, val(t2))
        cnt += 1
        if (k, X, D, c) in pts[:3]:
            print('place', k, X, D, c, 'residuals', mine_res, 'tau', t1)
    except (ZeroDivisionError, AssertionError) as e:
        if isinstance(e, AssertionError) and e.args and isinstance(e.args[0], tuple):
            raise
        print('skip', (k, X, D, c), type(e).__name__)
print('agreement at', cnt, 'points modulo', p)
