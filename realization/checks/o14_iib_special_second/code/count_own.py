"""Assemble our own per-group results (logs of this folder) into the sums of lem:iib-special:
sum b (= sum l_P), sum p (= sum k_P) and the column sums of the orders of X, E3, n6, D, u, T, c, Delta.
Newton and recurrence places use rule (iv) with our exact v(h) and v(tau): b = v(h), p = max(0, -v(tau)).
Usage: python3 count_own.py LOGDIR CHATGPT_CHECKS_LOG [classification file]"""
import re, sys, os, glob
from collections import defaultdict

L = sys.argv[1]
COLS = ['X', 'E3', 'n6', 'D', 'u', 'T', 'c', 'Delta']
groups = []   # (category, name, places, orders dict per place, b per place, p per place, label)

def add(cat, name, n, ords, b, p, label):
    groups.append((cat, name, n, ords, b, p, label))

# transverse
for line in open(os.path.join(L, 'transverse.log')):
    m = re.match(r'^(\w+) transverse (\d+) simple places; orders X E3 n6 D u T c Delta = ([-\d ]+);.*b = (-?\d+)', line)
    if m:
        add('transverse', m.group(1), int(m.group(2)), dict(zip(COLS, map(int, m.group(3).split()))), int(m.group(4)), 0, 'XH')
    m = re.match(r'^(dz|tz) centres (\d+), each with 6', line)
    if m:
        o = dict.fromkeys(COLS, 0); o['D' if m.group(1) == 'dz' else 'T'] = 1
        add('transverse', m.group(1), 6 * int(m.group(2)), o, 0, 0, 'XH')
# charts
insum = False
for line in open(os.path.join(L, 'charts.log')):
    if line.startswith('SUMMARY'):
        insum = True; continue
    if insum and line.strip():
        p = line.split()
        add('charts', p[0], int(p[1]), dict(zip(COLS, map(int, p[2:10]))), int(p[10]), 0, 'XH')
# arcs
def parse_nt(line):
    d = {}
    for k, v in re.findall(r'(\w+) = ("[^"]*"|[^,)]+)', line):
        d[k] = v.strip('"')
    return d
for f in ('arcs_cn.log', 'arcs_rest.log', 'arcs_arc0.log'):
    path = os.path.join(L, f)
    if not os.path.exists(path):
        continue
    for line in open(path):
        if line.startswith('(name ='):
            d = parse_nt(line)
            o = {c: int(d[c]) for c in COLS}
            n = 1 if 'rational root' in d['name'] else int(d['places'])
            add('arcs', d['name'], n, o, int(d['vh']), max(0, -int(d['vtau'])), 'X')
# zero-scale
zs = {}
for line in open(os.path.join(L, 'zeroscale.log')):
    m = re.match(r'^(zero\d|third): points (\d+); rows vanish true; Jacobian unit true', line)
    if m:
        zs[m.group(1)] = int(m.group(2))
bnd = {}
for line in open(os.path.join(L, 'zeroscale.log')):
    m = re.match(r'^\[X\] o = .*\((\d+) .*raw v\(h\) >= (\d+)', line)
    if m:
        bnd[m.group(1)] = int(m.group(2))
o = dict.fromkeys(COLS, 0); o['c'] = 1
add('zero-scale', 'n1 unit (110)', zs['zero0'], o, bnd['122'], 0, 'XH + P')
add('zero-scale', 'n1 unit, s = 0 (12)', zs['zero2'], o, bnd['122'], 0, 'XH + P')
add('zero-scale', 'n1 = 0 (80)', zs['zero1'], o, bnd['80'], 0, 'XH + P')
add('zero-scale', 'n1 = n2 = 0 (24)', zs['third'], o, bnd['24'], 0, 'XH + P')
for line in open(os.path.join(L, 'arcs_zs.log')):
    if line.startswith('(name ='):
        d = parse_nt(line)
        add('zero-scale', d['name'], int(d['places']), {c: int(d[c]) for c in COLS}, int(d['vh']), max(0, -int(d['vtau'])), 'X')
# other pure zeros of Delta
txt = open(os.path.join(L, 'deltares.log')).read()
m = re.search(r'multiplicity 1: degree (\d+)\n   factor degrees: \[(\d+)\]', txt)
o = dict.fromkeys(COLS, 0); o['Delta'] = 1
add('other pure', 'simple zeros of Res_k(C, Delta)', int(m.group(1)), o, 3, 0, 'X + P')

# Newton and recurrence branches: classification file lines "key ib category name"
cls = {}
if len(sys.argv) > 3:
    for line in open(sys.argv[3]):
        if line.strip() and not line.startswith('#'):
            fname, ib, cat, name = line.split(None, 3)
            cls[(fname, int(ib))] = (cat, name.strip())
for f in sorted(glob.glob(os.path.join(L, 'newton', '*.log'))):
    for line in open(f):
        m = re.match(r'^BRANCH (\w+) (\d+) places (\d+) e (\d+) path(.*?) :: vals ([-\d ]+) h (-?\d+) tau (-?\d+)', line)
        if not m:
            continue
        key, ib = m.group(1), int(m.group(2))
        if (os.path.basename(f), ib) not in cls:
            continue
        cat, name = cls[(os.path.basename(f), ib)]
        if cat == 'skip':
            continue
        v = list(map(int, m.group(6).split()))
        o = dict(zip(COLS, v[:7] + [v[9]]))
        add(cat, f'{key}{ib} {name}', int(m.group(3)), o, int(m.group(7)), max(0, -int(m.group(8))), 'X')
# origin (own lower bound) if available
po = os.path.join(L, 'origin.log')
if os.path.exists(po):
    t = open(po).read()
    mm = re.search(r'ORIGIN places (\d+) b (\d+) orders ([-\d ]+)', t)
    if mm:
        add('origin', 'origin', int(mm.group(1)), dict(zip(COLS, map(int, mm.group(3).split()))), int(mm.group(2)), 0, 'XH + P')

# fallback [Q]: ChatGPT's Newton records not matched by our branches (checks.log), and recurrence rows of count.py
matched = set(name.split()[0] for (cat, name, n, o, b, p, lab) in groups if cat == 'newton')
matched = set(x[len(x.split()[0]) - len(x.split()[0]):] for x in matched)
mnames = set()
for (cat, name, n, o, b, p, lab) in groups:
    if cat == 'newton':
        mnames.add(name.split()[1])          # e.g. 'zero2'
if len(sys.argv) > 2:
    for line in open(sys.argv[2]):
        m = re.match(r'^(\w+) (\d+) (\d+) (\d+) (.*?) vals ([-\d ]+) value (-?\d+) (.*)$', line)
        if not m:
            continue
        key, idx = m.group(1), int(m.group(2))
        if f'{key}{idx}' in mnames:
            continue
        v = list(map(int, m.group(6).split()))
        mt = re.search(r' tau (-?\d+) ', line)
        pval = max(0, -int(mt.group(1))) if mt else 0
        add('newton', f'{key}{idx} (ChatGPT value, not recomputed)', int(m.group(3)), dict(zip(COLS, v[:7] + [v[9]])), int(m.group(7)), pval, 'Q')
own_rec = defaultdict(int)
for (cat, name, n, o, b, p, lab) in groups:
    if cat == 'recurrence':
        own_rec[name.split()[1]] += n
for nm, n, o, b in (('Aq', 40, (0, 2, 0, 0, 0, 0, 0, 0), 6), ('Cq', 20, (0, 2, 0, 0, 3, 0, 0, 0), 2), ('Aj', 72, (0, 1, 0, 0, 0, 0, 0, 0), 3),
                    ('Bj', 36, (0, 1, 0, 0, 1, 0, 0, 0), 3), ('Cj', 18, (0, 2, 0, 0, 3, 0, 0, 0), 2), ('Bpure', 90, (0, 0, 0, 0, 1, 0, 0, 1), 3),
                    ('Cpure', 48, (0, 0, 0, 0, 3, 0, 0, 2), 2)):
    if n - own_rec[nm] > 0:
        add('recurrence', f'x {nm} (count.py row, not recomputed here)', n - own_rec[nm], dict(zip(COLS, o)), b, 0, 'Q')

# sums
cats = defaultdict(lambda: [0, 0, 0, dict.fromkeys(COLS, 0)])
for cat, name, n, o, b, p, lab in groups:
    c = cats[cat]
    c[0] += n; c[1] += n * b; c[2] += n * p
    for k in COLS:
        c[3][k] += n * o[k]
tot = [0, 0, dict.fromkeys(COLS, 0)]
print(f"{'category':12s} {'places':>7s} {'sum b':>7s} {'sum p':>6s}  " + ' '.join(f'{k:>6s}' for k in COLS))
for cat, (n, sb, sp, cs) in cats.items():
    print(f"{cat:12s} {n:7d} {sb:7d} {sp:6d}  " + ' '.join(f'{cs[k]:6d}' for k in COLS))
    tot[0] += sb; tot[1] += sp
    for k in COLS:
        tot[2][k] += cs[k]
print(f"{'TOTAL':12s} {'':7s} {tot[0]:7d} {tot[1]:6d}  " + ' '.join(f'{tot[2][k]:6d}' for k in COLS))
print(f"bound sum p - 3 sum b = {tot[1] - 3 * tot[0]}")
own = [g for g in groups if g[6] != 'Q']
print(f"of which own (labels X, XH): places {sum(g[2] for g in own)}, sum b {sum(g[2]*g[4] for g in own)}, sum p {sum(g[2]*g[5] for g in own)}; quoted [Q]: {sum(g[2] for g in groups if g[6] == 'Q')} places")
print("\nper group:")
for cat, name, n, o, b, p, lab in groups:
    print(f"  {cat:11s} {name:45s} places {n:5d} b {b:4d} p {p:2d} [{lab}] " + ' '.join(str(o[k]) for k in COLS))
