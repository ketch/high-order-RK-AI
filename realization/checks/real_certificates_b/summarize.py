"""Checker B: table of the linear-tableau results from logs/lin_*.log"""
import re, sys, glob

rows = []
for fn in sorted(glob.glob('logs/lin_*.log')):
    t = open(fn).read()
    name = fn[len('logs/lin_'):-4]
    V = re.search(r'sign changes of b by node V = (\d+), #b>0 = (\d+), #b<0 = (\d+)', t)
    lin = re.search(r'linear \(word\) conditions.*max error (\S+)', t).group(1)
    blocks = re.split(r'\n== k = ', t)[1:]
    per = {}
    for bl in blocks:
        k = int(bl.split(',')[0])
        d = int(re.search(r'd_k = dim F_k = (\d+)', bl).group(1))
        c3 = re.search(r'Cor3 bound g_m = (\d+): (\w+)', bl)
        r = re.search(r'rank on live support r = (\d+)', bl).group(1)
        c2 = re.search(r'Cor2: .*violations (\d+); fewest sign changes among nonzero measures: (.*) \(need >= m\+1 = (\d+)\)', bl)
        c4 = re.search(r'Cor4: (\d+) polynomials Q \((.*?)\); failures (\d+); smallest slack (-?\d+) at Q = (\S+)', bl)
        g = re.search(r'mp margin (\S+), dual residual .*? (\S+)$', bl, re.M)
        per[k] = dict(d=d, r=int(r), g=int(c3.group(1)), c3=c3.group(2), c2v=int(c2.group(1)), c2min=c2.group(2),
                      c4fail=int(c4.group(3)), c4slack=int(c4.group(4)), c4Q=c4.group(5),
                      gm=g.group(1) if g else '-', gd=g.group(2) if g else '-')
    rows.append((name, V.groups(), lin, per))

for name, V, lin, per in rows:
    ks = sorted(per)
    top = ks[-1]
    c3ok = all(per[k]['c3'] == 'holds' for k in ks)
    c2ok = all(per[k]['c2v'] == 0 for k in ks)
    c4 = ' '.join('%d:%d' % (k, per[k]['c4slack']) for k in ks if k >= 3)
    c4top = per[top]['c4slack']
    g3 = per[3]['gm']
    g4 = per[4]['gm']
    gpos = [k for k in ks if per[k]['gm'] not in ('-',) and float(per[k]['gm']) > 1e-12]
    viol4 = any(per[k]['c4slack'] < 0 for k in ks)
    viol5 = len(gpos) > 0
    print('%-26s lin.err %-8s V=%s n+=%s n-=%s | Cor2 ok %s Cor3 ok %s | Cor4 slack by k %s (top Q %s) | Gordan margin k=3 %s (dual res %s), k=4 %s | positive at k=%s | violates: Cor4 %s, Cor5 %s' % (
        name, lin, V[0], V[1], V[2], c2ok, c3ok, c4, per[top]['c4Q'], g3, per[3]['gd'], g4, gpos, viol4, viol5))
n4 = sum(1 for _, _, _, per in rows if any(per[k]['c4slack'] < 0 for k in per))
n5 = sum(1 for _, _, _, per in rows if any(per[k]['gm'] != '-' and float(per[k]['gm']) > 1e-12 for k in per))
nb = sum(1 for _, _, _, per in rows if any(per[k]['c4slack'] < 0 for k in per) or any(per[k]['gm'] != '-' and float(per[k]['gm']) > 1e-12 for k in per))
print('\n%d tableaux; violating Cor4 (some k, some Q): %d; violating Cor5 (positive margin > 1e-12 at some k): %d; violating at least one: %d'
      % (len(rows), n4, n5, nb))
