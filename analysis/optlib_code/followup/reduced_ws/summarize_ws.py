"""Summarize the interleaved reduced-parametrization run (run_ws_reduced.sh): NonlinearSolve LM with geodesic
acceleration (rgeo) vs MINPACK (rminpack, the rkjit reduced search).

Reports, over the starts finished by BOTH arms: successes, Wilson 95% intervals, process CPU s per start and
per success (per-start clock()/process_time(), excluding worker start-up), the posterior probability that
rgeo has the higher success rate (independent flat Beta(1,1) priors, so Beta(1+k, 1+n-k) posteriors;
computed by numerical integration), and a recheck of every saved solution: full order-p residual with rkjit,
D(1), max |coef|, at most 300 MINPACK evaluations of polishing, and the node structure (c_2, c_s,
coincident nodes |c_i - c_j| < 1e-8, nodes outside [0, 1]).
Usage: python3 summarize_ws.py outdir s p"""
import glob, os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import beta
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("RK_SEARCH", os.path.join(HERE, "../../../../search")))
from rkjit import TriJac, residual_fn  # noqa: E402

outdir, s, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])


def wilson(k, n, z=1.96):
    ph = k / n; d = 1 + z * z / n; c = (ph + z * z / (2 * n)) / d
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def p_greater(k1, n1, k2, n2):
    """P(theta1 > theta2) for independent Beta(1+k, 1+n-k) posteriors."""
    t = np.linspace(0, 1, 200001)
    return float(np.trapezoid(beta.pdf(t, 1 + k1, 1 + n1 - k1) * beta.cdf(t, 1 + k2, 1 + n2 - k2), t))


arms = {}
for fn in glob.glob(os.path.join(outdir, f"log_*_s{s}_p{p}_*.txt")):
    for line in open(fn):
        w = line.split()
        arms.setdefault(w[0], {})[int(w[3])] = dict(succ=int(w[4]), ro=float(w[5]), rd=float(w[6]),
                                                     mc=float(w[7]), wall=float(w[9]), cpu=float(w[10]))
common = sorted(set.intersection(*[set(d) for d in arms.values()]))
print(f"(s,p) = ({s},{p}), reduced parametrization; starts finished by both arms: {len(common)}")
print("| arm | starts | successes | rate [95% CI] | CPU s / start | CPU s / success | wall s / success |")
print("|---|---|---|---|---|---|---|")
summ = {}
for arm in sorted(arms):
    d = arms[arm]; n = len(common); k = sum(d[i]["succ"] for i in common)
    cpu = sum(d[i]["cpu"] for i in common); wall = sum(d[i]["wall"] for i in common)
    lo, hi = wilson(k, n); summ[arm] = (k, n)
    print(f"| {arm} | {n} | {k} | {100*k/n:.2f}% [{100*lo:.2f}, {100*hi:.2f}] | {cpu/n:.2f} | "
          f"{('%.0f' % (cpu/k)) if k else '- (%.0f total)' % cpu} | {('%.0f' % (wall/k)) if k else '-'} |")
if {"rgeo", "rminpack"} <= set(summ):
    (k1, n1), (k2, n2) = summ["rgeo"], summ["rminpack"]
    print(f"\nP(rate_geo > rate_minpack | data), flat Beta priors: {p_greater(k1, n1, k2, n2):.3f}")
    a = {i for i in common if arms["rgeo"][i]["succ"]}; b = {i for i in common if arms["rminpack"][i]["succ"]}
    print(f"starts solved by both: {sorted(a & b)}; rgeo only: {sorted(a - b)}; rminpack only: {sorted(b - a)}")
    for arm in ("rgeo", "rminpack"):
        ro = np.array([arms[arm][i]["ro"] for i in common])
        print(f"{arm}: final max order residual quantiles (10/50/90%): "
              f"{np.quantile(ro, 0.1):.1e} / {np.quantile(ro, 0.5):.1e} / {np.quantile(ro, 0.9):.1e}; "
              f"fraction with max|coef| >= 49.9 (at the bound-penalty edge): "
              f"{np.mean([arms[arm][i]['mc'] >= 49.9 for i in common]):.2f}")

tj = TriJac(s, p, True); f = residual_fn(tj); m = s * (s - 1) // 2
fun = lambda x: f(x).copy(); jac = lambda x: tj(x)[1].copy()
print("\n| solution | max order res (rkjit) | max D(1) | max coef | after <=300 MINPACK evals | c_s | coincident nodes (1-based stages) | nodes outside [0,1] |")
print("|---|---|---|---|---|---|---|---|")
for fn in sorted(glob.glob(os.path.join(outdir, f"rsol_*_s{s}_p{p}_k*.txt"))):
    x = np.array([float(l) for l in open(fn) if l.strip()])
    A = np.zeros((s, s)); A[np.tril_indices(s, -1)] = x[:m]; b = x[m:]; c = A.sum(1)
    ro = np.max(np.abs(fun(x))); rd = np.max(np.abs(b @ A - b * (1 - c)))
    res = least_squares(fun, x, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
    r1 = np.max(np.abs(fun(res.x)))
    groups = []
    for i in range(s):
        for j in range(i + 1, s):
            if abs(c[i] - c[j]) < 1e-8:
                groups.append(f"{i+1}={j+1} ({c[i]:.6f})")
    out = [f"{i+1}:{c[i]:.4f}" for i in range(s) if c[i] < -1e-12 or c[i] > 1 + 1e-12]
    print(f"| {os.path.basename(fn)[5:-4]} | {ro:.1e} | {rd:.1e} | {np.max(np.abs(x)):.1f} | {r1:.1e} | "
          f"{c[-1]:.6f} | {', '.join(groups) or 'none'} | {', '.join(out) or 'none'} |")
    print(f"|   c = | {' '.join('%.5f' % v for v in c)} | b_zero = {[i+1 for i in range(s) if abs(b[i]) < 1e-12]}; "
          f"c_4 - 2 c_3 = {c[3] - 2 * c[2]:.1e} |||||")
