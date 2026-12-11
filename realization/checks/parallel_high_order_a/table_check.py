"""Check A: recompute the LB and GBS-family parts of every cell of the Pareto table (NOTES Section 4) with own code.
GBS(2,4,..,2r): chains of 2j - 1 stages (j = 1..r) after the shared stage 1: s = 1 + r^2, depth 2r.
oddGBS(1,3,..,2r-1): chains of 2j - 2 stages (j = 1..r): s = 1 + r(r-1), depth 2r - 1 (FINDINGS 204: (p^2+3)/4).
Width at D >= depth: chains are independent, longest chain = depth - 1 <= D - 1, so McNaughton's wrap-around gives
ceil((s-1)/(D-1)) and the counting bound shows this is optimal for the tableau.
LB = max(1, ceil((S_lb(p) - 1)/(D - 1))) with S_lb from figures/lower_bounds.txt and stage_bounds.md."""
import re, os, math
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
SLB = {9: 13, 10: 15, 11: 17}           # stage_bounds.md table (lower bound column)
for l in open(os.path.join(ROOT, 'figures', 'lower_bounds.txt')):
    if l.strip() and not l.startswith('#'):
        a, b = l.split()[:2]; SLB[int(a)] = int(b)
def stages(q):
    if q % 2 == 0:
        r = q // 2; s = 1 + sum(2 * j - 1 for j in range(1, r + 1))
    else:
        r = (q + 1) // 2; s = 1 + sum(2 * j - 2 for j in range(1, r + 1))
        assert s == (q * q + 3) // 4
    return s
def G(p, D):
    return min(-(-(stages(q) - 1) // (D - 1)) for q in range(p, D + 1) if q >= 2)
def LB(p, D):
    return max(1, -(-(SLB[p] - 1) // (D - 1)))
T = open(os.path.join(ROOT, 'realization', 'parallel', 'high_order', 'table_pareto.md')).read().splitlines()
hdr = [l for l in T if l.startswith('| p |')][0]
deltas = [int(x) for x in re.findall(r'D=p\+(\d+)', hdr)]
bad = []; nstar = 0; ncell = 0; gaps = []
for l in T:
    m = re.match(r'\| (\d+) \| (\d+) \|(.*)', l)
    if not m:
        continue
    p, slb = int(m.group(1)), int(m.group(2))
    if slb != SLB[p]:
        bad.append(('S_lb', p, slb, SLB[p]))
    cells = [c.strip() for c in m.group(3).split('|') if c.strip()]
    for d, c in zip(deltas, cells):
        D = p + d; ncell += 1
        mm = re.match(r'(\d+)(\*?) ([GST]+) / (\d+)', c)
        w, star, src, lb = int(mm.group(1)), mm.group(2), mm.group(3), int(mm.group(4))
        if lb != LB(p, D): bad.append(('LB', p, D, lb, LB(p, D)))
        g = G(p, D)
        if 'G' in src and w != g: bad.append(('G value', p, D, w, g))
        if 'G' not in src and w >= g: bad.append(('G not larger', p, D, w, g))
        if w < lb: bad.append(('below LB', p, D, w, lb))
        if star:
            nstar += 1
            if src != 'T': bad.append(('star src', p, D, c))
            gaps.append((p, D, w, g))
print('cells', ncell, 'starred', nstar, 'problems', bad)
for p, D in [(100, 130), (100, 140), (52, 72), (30, 37), (32, 40), (14, 16), (23, 27), (19, 23), (40, 50)]:
    print('G(%d,%d)=%d LB=%d' % (p, D, G(p, D), LB(p, D)))
print('star cells with G - T:', sorted(set(g - w for p, D, w, g in gaps)))
print('p=100 G-T at D=130,140:', [(D, g - w) for p, D, w, g in gaps if p == 100])
print('p=30..60 star cells D>=p+15: G-T range', sorted(set(g - w for p, D, w, g in gaps if 30 <= p <= 60 and D - p >= 15)))
