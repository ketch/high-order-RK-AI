"""Summarize the modbranch.jl samples: one line per (family label, prime) and data tuple, counting places.
Lines whose v(h) or v(tau) is only a lower bound at the first precision are superseded by the next precision.
usage: modsummary.py LOG..."""
import re, sys, collections
rows = collections.Counter()
for path in sys.argv[1:]:
    p = None; pending = {}
    for line in open(path):
        m = re.match(r'^\[(\S+)\] p=(\d+)', line)
        if m: p = m.group(2)
        m = re.match(r'^RESULT \[(\S+)\] leaf:(.*?) \| e=(\d+) \| prec (\d+) \| vals X E3 n6 D u T c s beta delta: (.*?) \| m (\S+) \| v\(h\) (\S+) \| v\(tau\) (\S+) \| X: (\S+) ', line)
        if not m: continue
        lab, leaf, e, prec, vals, mm, h, tau, X = m.groups()
        fam = re.sub(r'_\d+$', '', lab)
        key = (lab, leaf, X)
        pending[key] = (fam, p, leaf.strip(), e, vals, mm, h, tau)
    for v in pending.values():
        rows[v] += 1
print(f"{'family':<12} {'prime':<8} {'leaf':<28} e  orders(X E3 n6 D u T c s beta delta)  m   v(h) v(tau)  places")
for (fam, p, leaf, e, vals, mm, h, tau), n in sorted(rows.items()):
    print(f"{fam:<12} {p:<8} {leaf:<28} {e}  {vals:<36} {mm:>3} {h:>5} {tau:>5}  {n}")
