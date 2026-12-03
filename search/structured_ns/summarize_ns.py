"""Summarize the geodesic-NS calibration and compare with scipy on the same starts.

Usage: python3 summarize_ns.py DESIGN outdir [scipy_log]
- Reads outdir/log_nsgeo_*.txt, rechecks every saved solution (outdir/sol_nsgeo_*_k*.txt, the full x)
  with rkjit (all order conditions up to order p) and D(1) and the imposed node values.
- scipy_log (default ../calib_lm_stepanov15.txt): per-start results of scipy MINPACK LM on the same
  starts; compares successes start by start.
Success counts get 95% Clopper-Pearson intervals.
"""
import glob
import os
import sys

import numpy as np
from scipy.stats import beta, binomtest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import designs  # noqa: E402
from rkjit import TriJac, residual_fn  # noqa: E402


def ci(k, n):
    lo = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return lo, hi


def main():
    name, outdir = sys.argv[1], sys.argv[2]
    scipy_log = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "..", "calib_lm_stepanov15.txt")
    d = designs.DESIGNS[name]
    s, p = len(d["node"]), d["p"]
    m = s * (s - 1) // 2
    rows = []
    for f in sorted(glob.glob(os.path.join(outdir, f"log_nsgeo_{name}_k*.txt"))):
        for line in open(f):
            if not line.startswith("#"):
                rows.append(line.split())
    ks = [int(r[1]) for r in rows]
    assert len(ks) == len(set(ks)), "duplicate starts in logs"
    n = len(rows)
    ok = {int(r[1]) for r in rows if r[2] == "ok"}
    cpu = np.array([float(r[4]) for r in rows])
    lo, hi = ci(len(ok), n)
    print(f"geodesic NS: {len(ok)}/{n} = {100 * len(ok) / n:.2f}% (95% CI {100 * lo:.2f}-{100 * hi:.2f}%), "
          f"CPU/start mean {cpu.mean():.2f} s, median {np.median(cpu):.2f} s, "
          f"CPU per success {cpu.sum() / max(1, len(ok)):.0f} s"
          + (f" (95% range {cpu.sum() / (hi * n):.0f}-{cpu.sum() / (lo * n):.0f})" if ok else ""))
    outc = {}
    for r in rows:
        outc[r[2]] = outc.get(r[2], 0) + 1
    print("  outcomes:", outc, " retcodes of successes:",
          sorted({r[7] for r in rows if r[2] == "ok"}))
    # recheck solutions with rkjit
    f = residual_fn(TriJac(s, p))
    worst = 0.0
    for k in sorted(ok):
        x = np.array([float(v) for v in open(os.path.join(outdir, f"sol_nsgeo_{name}_k{k}.txt"))])
        assert len(x) == m + s
        r = f(x)
        A = np.zeros((s, s))
        A[np.tril_indices(s, -1)] = x[:m]
        b = x[m:]
        c = A.sum(1)
        d1 = b @ A - b * (1 - c)
        nodes = max(abs(c[i] - v) for i, v in enumerate(d["node"]) if v is not None)
        worst = max(worst, np.max(np.abs(r)), np.max(np.abs(d1)), nodes)
    print(f"  rkjit recheck of {len(ok)} solutions: max over order conditions, D(1) and fixed nodes = {worst:.2e}")
    # comparison with scipy on the same starts
    if os.path.exists(scipy_log):
        sc = {}
        for line in open(scipy_log):
            if line.startswith("#"):
                continue
            t = line.split()
            if t[1] == "scipy":
                sc[int(t[0])] = (t[2] == "ok", float(t[4]))
        common = sorted(set(ks) & set(sc))
        sok = {k for k in common if sc[k][0]}
        nok = ok & set(common)
        both, only_ns, only_sc = len(nok & sok), len(nok - sok), len(sok - nok)
        slo, shi = ci(len(sok), len(common))
        scpu = np.array([sc[k][1] for k in common])
        print(f"scipy (earlier run, same {len(common)} starts): {len(sok)} = {100 * len(sok) / len(common):.2f}% "
              f"(95% CI {100 * slo:.2f}-{100 * shi:.2f}%), CPU/start mean {scpu.mean():.2f} s, "
              f"CPU per success {scpu.sum() / max(1, len(sok)):.0f} s")
        pv = binomtest(only_ns, only_ns + only_sc, 0.5).pvalue if only_ns + only_sc else 1.0
        print(f"  same starts: both {both}, NS only {only_ns}, scipy only {only_sc}; exact McNemar p = {pv:.3g}")


if __name__ == "__main__":
    main()
