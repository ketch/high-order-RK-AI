"""Group rows of the round-10 table (checks.log lines 'NAME X E3 n6 D u T c Delta l k', read as data) recomputed
from our branch results: places * orders, l = places * v(h), k = places * max(0, -v(tau)); and the sheet
accounting of each run (followed sheets + skipped sheets = [Q(k*):Q] * fibre multiplicity)."""
import re, sys, glob, os
cglog, logdir = sys.argv[1], sys.argv[2]
rows = {}
for line in open(cglog):
    m = re.match(r'^((?:zeroX|inf)\d+) (-?\d+(?: -?\d+){9})\s*$', line)
    if m:
        rows[m.group(1)] = [int(x) for x in m.group(2).split()]
cmp = {}
for line in open(os.path.join(logdir, '..', 'compare_newton.log')):
    m = re.match(r'^MATCH (\w+): places (\d+) e (\d+) vals ([-\d ]+) h (-?\d+) tau (-?\d+)', line)
    if m:
        pl = int(m.group(2)); v = [int(x) for x in m.group(4).split()]
        X, E3, n6, D, u, T, c, s, b, Dl = v
        h, tau = int(m.group(5)), int(m.group(6))
        cmp[m.group(1)] = [pl * x for x in (X, E3, n6, D, u, T, c, Dl)] + [pl * h, pl * max(0, -tau)]
ok = 0
for k in sorted(rows, key=lambda s: (s.rstrip('0123456789'), int(re.sub(r'\D', '', s)))):
    a, b = rows[k], cmp.get(k)
    same = a == b
    ok += same
    print(f"{k:8s} table {a}  ours {b}  {'same' if same else 'DIFFERENT'}")
print(f"{ok} of {len(rows)} group rows identical")
print("sum l, sum k over these 19 records: ours", sum(cmp[k][8] for k in cmp), sum(cmp[k][9] for k in cmp),
      " table", sum(rows[k][8] for k in rows), sum(rows[k][9] for k in rows))
tot = {}
for f in sorted(glob.glob(os.path.join(logdir, '*.log'))):
    t = open(f).read()
    key = re.search(r'^(\w+): local polynomial', t, re.M).group(1)
    mu = int(re.search(r'fibre multiplicity of X\*(?: = inf)? at k\*: (\d+)', t).group(1))
    acc = int(re.search(r'sheets accounted (\d+)', t).group(1))
    sk = int(re.search(r'skipped sheets (\d+)', t).group(1))
    print(f"{os.path.basename(f)}: followed {acc} + skipped {sk} = {acc + sk} (fibre multiplicity {mu}) {'ok' if acc + sk == mu else 'MISMATCH'}")
    tot.setdefault(key, []).append(acc)
for key, v in tot.items():
    print(f"{key}: followed sheets over all runs {sum(v)}")
