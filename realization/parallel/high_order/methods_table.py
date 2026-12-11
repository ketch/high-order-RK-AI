"""Table of the stored exact methods (methods/*.txt): stages, depth, W(D) for D = depth..depth+4 with the GBS family's
width, and the largest coefficients."""
import glob, os, re, sys
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sched as S
from pareto import gbs, lb
CHECKS = dict(l.split(None, 1) for l in sys.argv[1:]) if False else {}
rows = []
for f in sorted(glob.glob(os.path.join(HERE, 'methods', '*.txt'))):
    b = os.path.basename(f)
    p = int(re.search(r'_p(\d+)_', b).group(1))
    s, A, bb, head = S.read_tableau(f)
    keep, P, info = S.graph(s, A, bb, 0.0)
    d = max(S.levels(P)) + 1
    ws = []
    for D in range(d, d + 5):
        w, st, prof = S.min_width(P, D, 30)
        ws.append('%d (%d)' % (w, gbs(p, D)[0]))
    ma = max(abs(Fr(l.split()[3])) for l in open(f) if l.startswith('a '))
    mb = max(abs(Fr(l.split()[2])) for l in open(f) if l.startswith('b '))
    rows.append((p, d, s, b, ws, float(ma), float(mb)))
print('| file (`methods/`) | order p | stages | depth | W(D) (GBS family) for D = depth, ..., depth+4 | counting bound at D = depth | max abs a, b |')
print('|---|---|---|---|---|---|---|')
for p, d, s, b, ws, ma, mb in sorted(rows):
    print('| `%s` | %d | %d | %d | %s | %d | %.1e, %.1e |' % (b, p, s, d, ', '.join(ws), lb(p, d), ma, mb))
