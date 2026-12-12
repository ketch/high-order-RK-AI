"""Summarize search.jl logs: starts, candidates, best residual, and near-miss table by smallest node gap.
usage: python3 bins.py LOG [LOG ...]   (pooled over the logs given)"""
import sys, math, collections

edges = [0, 1e-4, 3e-4, 1e-3, 1.5e-3, 3e-3, 1e-2, 3e-2, 1e-1, math.inf]
rows = []
for fn in sys.argv[1:]:
    for ln in open(fn):
        if ln.startswith('#'):
            continue
        w = ln.split()
        rows.append(dict(res=float(w[1]), gap=float(w[2]), i=int(w[3]), j=int(w[4]),
                         mx=float(w[5]), it=int(w[6]), sec=float(w[7])))
n = len(rows)
if n == 0:
    print('no rows'); sys.exit()
cand = [r for r in rows if r['res'] < 1e-10]
best = min(rows, key=lambda r: r['res'])
cpu = sum(r['sec'] for r in rows)
print(f"starts {n}  candidates(res<1e-10) {len(cand)}  CPU {cpu/3600:.2f} h  starts/h {n/(cpu/3600):.0f}")
print(f"best res {best['res']:.2e} (gap {best['gap']:.2e}, pair ({best['i']},{best['j']}), max|A,b| {best['mx']:.1f})")
print("gap bin            | end points | candidates | best res | median res")
for lo, hi in zip(edges[:-1], edges[1:]):
    b = [r for r in rows if lo <= r['gap'] < hi]
    if not b:
        continue
    rs = sorted(r['res'] for r in b)
    print(f"[{lo:.1e}, {hi:.1e}) | {len(b):6d} | {sum(r['res'] < 1e-10 for r in b):4d} | {rs[0]:.2e} | {rs[len(rs)//2]:.2e}")
near = [r for r in rows if r['res'] < 1e-5]
cp = collections.Counter((r['i'], r['j']) for r in near)
print(f"near-misses res<1e-5: {len(near)}; closest pair counts: " +
      ", ".join(f"c{i}c{j}:{m}" for (i, j), m in cp.most_common(6)))
