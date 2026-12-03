"""Summarize free-search solutions (out/free/sol_geo_s{s}_p{p}_k{k}.txt) and logs.
Usage: python summarize_free.py <outdir>   -> table per case and out/free_summary.csv"""
import glob, os, re, sys
from collections import defaultdict
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../search"))
from rkfast import Evaluator
D = sys.argv[1]
starts = defaultdict(int); succ = defaultdict(int)
for f in glob.glob(os.path.join(D, "log_geo_*.txt")):
    for line in open(f):
        w = line.split()
        key = (int(w[1]), int(w[2])); starts[key] += 1; succ[key] += int(w[4])
rows = defaultdict(list)
for f in sorted(glob.glob(os.path.join(D, "sol_geo_*.txt"))):
    s, p, k = map(int, re.findall(r"s(\d+)_p(\d+)_k(\d+)", f)[0])
    x = np.loadtxt(f); ev = Evaluator(s, p); res = np.max(np.abs(ev.residual(x)))
    A, b = ev.unpack(x); c = A.sum(1)
    d1 = b @ A - b * (1 - c)
    tol = 1e-7
    used = [j for j in range(s) if abs(b[j]) > tol]
    jl = used[-1]
    rows[(s, p)].append(dict(k=k, res=res, cs=c[-1], bs=b[-1], jl=jl + 1, cjl=c[jl], d1=np.max(np.abs(d1)),
                             maxc=np.max(np.abs(x)), nzb=len(used)))
out = open(os.path.join(D, "..", "free_summary.csv"), "w")
print("s,p,k,maxres,c_s,b_s,last_stage_b_nonzero,c_of_that_stage,max_D1_defect,max_coef,n_nonzero_b", file=out)
for key in sorted(starts):
    s, p = key; R = rows[key]
    print(f"\n(p,s)=({p},{s}): starts {starts[key]}, successes {succ[key]} (solutions saved {len(R)})")
    if not R: continue
    cs1 = sum(abs(r['cs'] - 1) < 1e-6 for r in R)
    cl1 = sum(abs(r['cjl'] - 1) < 1e-6 for r in R)
    bs0 = sum(abs(r['bs']) <= 1e-7 for r in R)
    d1 = sum(r['d1'] < 1e-6 for r in R)
    print(f"  c_s = 1: {cs1};  b_s = 0: {bs0};  c = 1 at last stage with b != 0: {cl1};  D(1) holds (<1e-6): {d1}")
    vals = sorted(set(round(r['cs'], 6) for r in R))
    print(f"  distinct c_s (6 digits): {len(vals)}: {vals[:12]}{' ...' if len(vals) > 12 else ''}")
    vl = sorted(set(round(r['cjl'], 6) for r in R))
    print(f"  distinct c at last stage with b != 0: {len(vl)}: {vl[:12]}{' ...' if len(vl) > 12 else ''}")
    print(f"  max residual {max(r['res'] for r in R):.1e}; max|coef| range {min(r['maxc'] for r in R):.2g}..{max(r['maxc'] for r in R):.2g}; "
          f"min |D(1)| defect {min(r['d1'] for r in R):.2e}")
    for r in R:
        print(f"{s},{p},{r['k']},{r['res']:.2e},{r['cs']:.12g},{r['bs']:.6g},{r['jl']},{r['cjl']:.12g},{r['d1']:.3e},{r['maxc']:.3g},{r['nzb']}", file=out)
