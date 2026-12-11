"""Bottom-up vs top-down generation lists at large p of the worst form for bottom-up doubling
(n - 1 slightly above a full bottom-up K = 2^(k+2) - 3). Prints (D - p)/sqrt p and (D_spread - p)/sqrt p."""
import math, bounds
for k in range(6, 16):
    Kfull = 2 ** (k + 2) - 3
    n = Kfull + 1 + 1 + int(math.sqrt(Kfull))       # last generation (Kfull+1, n-1) short
    p = 2 * n + 1
    W = math.ceil(math.sqrt(p)) + 2
    row = [p]
    for gf in (bounds.gens_topdown, bounds.gens_bottomup):
        o = bounds.schedule(p, gf(n), n, W)
        assert o['fits']
        row += [(o['D'] - p) / p ** .5, o['D'] - p - 4.5 * p ** .5, (o['D_spread'] - p) / p ** .5,
                o['D_spread'] - p - 5.5 * p ** .5]
    print('p=%d  topdown: (D-p)/sqrt p=%.3f excess4.5=%.1f (Ds-p)/sqrt p=%.3f excess5.5=%.1f | '
          'bottomup: %.3f excess4.5=%.1f %.3f excess5.5=%.1f' % tuple(row), flush=True)
