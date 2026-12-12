"""Classify refine_b.jl outputs (.refout): genuine = last residual < 1e-60; slow = last < 1e-15 but not genuine
(linear convergence, singular or not decided); spurious = otherwise. Usage: python3 classify.py f.refout ..."""
import sys
tot = [0, 0, 0]
for fn in sys.argv[1:]:
    g = sl = sp = 0
    for l in open(fn):
        if not l.startswith('line'):
            continue
        h = l.split('history')[1].split('|')[0].split()
        last = float(h[-1])
        if last < 1e-60:
            g += 1
        elif last < 1e-15:
            sl += 1
        else:
            sp += 1
    print('%-28s genuine %3d slow %3d spurious %3d' % (fn.split('/')[-1], g, sl, sp))
    tot = [tot[0] + g, tot[1] + sl, tot[2] + sp]
print('total genuine %d slow %d spurious %d' % tuple(tot))
