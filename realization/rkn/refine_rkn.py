"""Refine raw double solutions (sols/raw_*.txt) to 60 digits and write method files.
Usage: python3 refine_rkn.py outdir raw1 [raw2 ...]"""
import sys, os, re
from search_rkn import refine_mp, setup
outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
for fn in sys.argv[2:]:
    lines = open(fn).read().splitlines()
    m = re.search(r'p=(\d+) s=(\d+) (\w+) seed=(\d+) start=(\d+) res=(\S+)', lines[0])
    p, s, tag, seed, st, res = int(m[1]), int(m[2]), m[3], m[4], m[5], m[6]
    x0 = [float(v) for v in lines[1].split()]
    lin = tag == 'lin'
    xr, hist = refine_mp(x0, p, s, lin)
    print(fn, 'refinement:', ' '.join(f'{h:.1e}' for h in hist), flush=True)
    if hist[-1] > 1e-18:
        print('  NOT stored (residual too large)', flush=True)
        continue
    trees, idxA, idxc, idxd, idxb, P, conds = setup(p, s, lin)
    out = os.path.join(outdir, f's{s}_p{p}_{tag}lm_{seed}_{st}.txt')
    with open(out, 'w') as f:
        f.write(f'# explicit RKN method, order {p} ({"conditions of linear problems only" if lin else "all SN-tree conditions"}), {s} stages\n')
        f.write(f'# realization/rkn/search_rkn.py seed {seed} start {st} (double residual {res}); refine_rkn.py, 60 digits: residual 2-norm {hist[-1]:.3e}\n')
        f.write('# lines: "a i j value" (abar, strictly lower), "c i value", "d i value" (weights of y\'), "b i value" (weights of y)\n')
        for (i, j), q in idxA.items():
            f.write(f'a {i+1} {j+1} {xr[q]}\n')
        for i in range(s):
            f.write(f'c {i+1} {xr[idxc[i]]}\n')
        for i in range(s):
            f.write(f'd {i+1} {xr[idxd[i]]}\n')
        for i in range(s):
            f.write(f'b {i+1} {xr[idxb[i]]}\n')
    print('  stored', out, flush=True)
