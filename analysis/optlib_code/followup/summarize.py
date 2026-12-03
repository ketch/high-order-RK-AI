"""Summarize a follow-up run: success counts with Wilson 95% intervals, Fisher exact tests between arms,
wall time per success (sum of per-start times) and process CPU time per success (from time_ARM.txt,
/usr/bin/time -p; includes compilation/JIT warm-up), and a recheck of every saved solution with
rkjit (residual), its max |coefficient|, its c_2, and whether 300 MINPACK evaluations polish it to < 1e-14.
Usage: python3 summarize.py outdir s p"""
import glob, os, re, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import fisher_exact
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("RK_SEARCH", os.path.join(HERE, "../../../search")))
from rkjit import TriJac, residual_fn
outdir, s, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])

def wilson(k, n, z=1.96):
    ph = k / n; d = 1 + z * z / n; c = (ph + z * z / (2 * n)) / d
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)

arms = {}
for fn in glob.glob(os.path.join(outdir, f"log_*_s{s}_p{p}_*.txt")):
    for line in open(fn):
        w = line.split()
        if len(w) < 9 or w[0].startswith("#"):
            continue
        arms.setdefault(w[0], {})[int(w[3])] = (int(w[4]), float(w[8]), w[9] if len(w) > 9 else "")
cpu = {}
for fn in glob.glob(os.path.join(outdir, "time_*.txt")):
    arm = os.path.basename(fn)[5:-4].split("_k")[0]
    txt = open(fn).read()
    u = re.findall(r"^user\s+([\d.]+)", txt, re.M); sy = re.findall(r"^sys\s+([\d.]+)", txt, re.M)
    if u:
        cpu[arm] = cpu.get(arm, 0.0) + float(u[-1]) + float(sy[-1])
print(f"(s,p) = ({s},{p})")
print("| arm | starts | successes | rate [95% CI] | wall s (sum) | wall s / success | process CPU s / success |")
print("|---|---|---|---|---|---|---|")
summ = {}
for arm, d in sorted(arms.items()):
    n = len(d); k = sum(v[0] for v in d.values()); t = sum(v[1] for v in d.values())
    lo, hi = wilson(k, n); summ[arm] = (k, n)
    c = cpu.get(arm)
    print(f"| {arm} | {n} | {k} | {100*k/n:.1f}% [{100*lo:.1f}, {100*hi:.1f}] | {t:.0f} | "
          f"{t/k:.1f} | {('%.1f' % (c/k)) if (c and k) else ('-' if not c else 'n/a')} |" if k else
          f"| {arm} | {n} | 0 | 0.0% [0.0, {100*hi:.1f}] | {t:.0f} | - | - |")
names = sorted(summ)
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        (k1, n1), (k2, n2) = summ[names[i]], summ[names[j]]
        print(f"Fisher {names[i]} {k1}/{n1} vs {names[j]} {k2}/{n2}: p = {fisher_exact([[k1, n1-k1], [k2, n2-k2]]).pvalue:.2g}")
for arm, d in sorted(arms.items()):
    st = {}
    for v in d.values():
        key = v[2].split(",")[0]; st[key] = st.get(key, 0) + 1
    print(f"{arm} stop reasons: {st}")
# recheck saved solutions
tj = TriJac(s, p, True); f = residual_fn(tj)
fun = lambda x: f(x).copy(); jac = lambda x: tj(x)[1].copy()
m = s * (s - 1) // 2
print("\n| solution | max res (rkjit) | max coef | c_2 | after <=300 MINPACK evals | polishes < 1e-14 |")
print("|---|---|---|---|---|---|")
for fn in sorted(glob.glob(os.path.join(outdir, f"sol_*_s{s}_p{p}_k*.txt")), key=lambda q: (q.split("_")[1], int(q.split("_k")[-1][:-4]))):
    x = np.array([float(l.strip()) for l in open(fn) if l.strip()])
    r0 = np.max(np.abs(fun(x)))
    res = least_squares(fun, x, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
    r1 = np.max(np.abs(fun(res.x)))
    A = np.zeros((s, s)); A[np.tril_indices(s, -1)] = x[:m]
    print(f"| {os.path.basename(fn)[4:-4]} | {r0:.1e} | {np.max(np.abs(x)):.1f} | {A.sum(1)[1]:.1e} | {r1:.1e} | {'yes' if r1 < 1e-14 else 'no'} |")
