"""Control: one-end solutions found by fp_sweep.py (p = 23) satisfy ChatGPT's exported branch-3 circuits.
Usage: python3 circuit_consistency.py PATH/TO/order14-24/interior   (uses its evaluate.py read-only)."""
import sys
sys.path.insert(0, sys.argv[1])
import evaluate as E
p = 23
d = E.read('branch3.json')
# (chart index, a, b, c, w, physical quintic from fp_sweep.py -v at p = 23)
pts = [(2, 3, 18, 3, 15, [20, 0, 10, 20, 14]), (3, 3, 16, 3, 15, [8, 0, 4, 8, 1]),
       (2, 3, 18, 2, 7, [4, 11, 14, 9, 14]), (1, 9, 7, 9, 2, [3, 22, 19, 6, 1])]
flags = {1: 'F4', 2: 'F2', 3: 'F2'}
for idx, a, b, c, w, fp in pts:
    bad, inp = E.chart(idx, a, b, p)
    h = [inp['h%d' % i] for i in range(1, 6)]; q = [inp['q%d' % i] for i in range(1, 6)]
    f = [fp[j - 1] * pow(c, -(5 - j), p) % p for j in range(1, 6)]
    s = h[4] * pow(f[4], -1, p) % p; f = [x * s % p for x in f]
    lams = {(f[j] - h[j]) * pow(q[j], -1, p) % p for j in range(5) if q[j]}
    assert len(lams) == 1
    inp.update(w=w, c=c, **{'lambda': lams.pop()})
    fails, out = E.circuit(d['single'][flags[idx]], inp, p)
    print('[M] chart', idx, flags[idx], 'opening ok' if not bad else 'OPENING FAILS', 'failed groups', fails,
          'physical quintic', out['physical_quintic'], 'expected', fp)
