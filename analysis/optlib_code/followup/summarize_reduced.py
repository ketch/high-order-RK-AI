"""Summarize the reduced-parametrization comparison at (s,p): NonlinearSolve LM geo/nogeo logs
(log_rgeo*, log_rnogeo*) and the reduced_search_fast.py --solver=minpack log (minpack/log_*), first N starts.
Success as in reduced_search.py: max|order res| < 1e-10 and max|D(1)| < 1e-10. Process CPU time from
time_ARM.txt (/usr/bin/time -p, includes compilation). Rechecks saved Julia solutions with rkjit and D(1).
Usage: python3 summarize_reduced.py outdir s p N"""
import glob, os, re, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.stats import fisher_exact
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("RK_SEARCH", os.path.join(HERE, "../../../search")))
from rkjit import TriJac, residual_fn
outdir, s, p, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])


def wilson(k, n, z=1.96):
    ph = k / n; d = 1 + z * z / n; c = (ph + z * z / (2 * n)) / d
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


arms = {}
for arm in ("rgeo", "rnogeo"):
    for fn in glob.glob(os.path.join(outdir, f"log_{arm}_s{s}_p{p}_*.txt")):
        for line in open(fn):
            w = line.split()
            if int(w[3]) < N:
                arms.setdefault(arm, {})[int(w[3])] = (int(w[4]), float(w[9]))
for fn in glob.glob(os.path.join(outdir, "minpack", f"log_s{s}_p{p}_*.txt")):
    for line in open(fn):
        if line.startswith("#"):
            continue
        w = line.split()
        if int(w[0]) < N:
            arms.setdefault("rminpack", {})[int(w[0])] = (int(float(w[1]) < 1e-10 and float(w[2]) < 1e-10), float(w[5]))
cpu = {}
for fn in glob.glob(os.path.join(outdir, "time_*.txt")):
    txt = open(fn).read()
    u = re.findall(r"^user\s+([\d.]+)", txt, re.M); sy = re.findall(r"^sys\s+([\d.]+)", txt, re.M)
    if u:
        cpu[os.path.basename(fn)[5:-4]] = float(u[-1]) + float(sy[-1])
print(f"reduced parametrization, (s,p) = ({s},{p}), first {N} starts")
print("| arm | starts | successes | rate [95% CI] | wall s (sum) | wall s / success | process CPU s / success |")
print("|---|---|---|---|---|---|---|")
summ = {}
for arm, d in sorted(arms.items()):
    n = len(d); k = sum(v[0] for v in d.values()); t = sum(v[1] for v in d.values())
    lo, hi = wilson(k, n); summ[arm] = (k, n); c = cpu.get(arm)
    print(f"| {arm} | {n} | {k} | {100*k/n:.1f}% [{100*lo:.1f}, {100*hi:.1f}] | {t:.0f} | "
          f"{(t/k) if k else float('nan'):.1f} | {('%.1f' % (c/k)) if (c and k) else '-'} |")
names = sorted(summ)
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        (k1, n1), (k2, n2) = summ[names[i]], summ[names[j]]
        print(f"Fisher {names[i]} {k1}/{n1} vs {names[j]} {k2}/{n2}: p = {fisher_exact([[k1, n1-k1], [k2, n2-k2]]).pvalue:.2g}")
if "rgeo" in arms and "rminpack" in arms:
    a = {k for k, v in arms["rgeo"].items() if v[0]}; b = {k for k, v in arms["rminpack"].items() if v[0]}
    print(f"starts solved by both rgeo and rminpack: {len(a & b)}; rgeo only {len(a - b)}; rminpack only {len(b - a)}")
tj = TriJac(s, p, True); f = residual_fn(tj); m = s * (s - 1) // 2
worst, nsol, maxc = 0.0, 0, []
for fn in glob.glob(os.path.join(outdir, f"rsol_*_s{s}_p{p}_k*.txt")):
    x = np.array([float(l) for l in open(fn) if l.strip()])
    A = np.zeros((s, s)); A[np.tril_indices(s, -1)] = x[:m]; b = x[m:]; c = A.sum(1)
    r = max(np.max(np.abs(f(x))), np.max(np.abs(b @ A - b * (1 - c))))
    worst = max(worst, r); nsol += 1; maxc.append(np.max(np.abs(x)))
if nsol:
    print(f"recheck of {nsol} saved Julia solutions with rkjit: worst max(order res, D(1)) = {worst:.1e}; "
          f"max|coef| range {min(maxc):.1f}-{max(maxc):.1f}")
