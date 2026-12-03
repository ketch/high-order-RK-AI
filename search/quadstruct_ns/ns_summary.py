"""Summarize qs_ns_driver.jl logs per design: starts, successes, CPU time, and the distribution of the final
max order residual (the success test is max|order res| < 1e-10).

Usage: python3 ns_summary.py logdir [logdir ...]
Reads every log_ns*_<DESIGN>_seed*_k*.txt below the given folders.
"""
import collections
import glob
import os
import re
import sys


def main():
    rows = collections.defaultdict(list)
    for d in sys.argv[1:]:
        for f in glob.glob(os.path.join(d, "**", "log_ns*_seed*_k*.txt"), recursive=True):
            m = re.match(r"log_ns(\w+?)_(.*)_seed(\d+)_k\d+-\d+\.txt", os.path.basename(f))
            alg, name, seed = m.group(1), m.group(2), m.group(3)
            for line in open(f):
                if line.startswith("#") or not line.strip():
                    continue
                k, ro, rd, mc, nsteps, sec, ret = line.split()
                rows[(alg, name)].append((float(ro), float(mc), float(sec), int(k), seed, ret))
    hdr = (f"{'alg':5s} {'design':44s} {'starts':>6s} {'succ':>4s} {'CPU h':>6s} {'s/start':>7s} "
           f"{'<1e-8':>6s} {'<1e-6':>6s} {'<1e-4':>6s} {'<1e-3':>6s}  best non-success (max|coef|, start)")
    print(hdr)
    for (alg, name), v in sorted(rows.items()):
        n = len(v)
        succ = sum(r < 1e-10 for r, *_ in v)
        cpu = sum(t for _, _, t, *_ in v)
        frac = lambda th: f"{100 * sum(r < th for r, *_ in v) / n:5.1f}%"
        rest = sorted(x for x in v if x[0] >= 1e-10)
        best = f"{rest[0][0]:.2e} ({rest[0][1]:.3g}, seed {rest[0][4]} k {rest[0][3]})" if rest else "-"
        print(f"{alg:5s} {name:44s} {n:6d} {succ:4d} {cpu / 3600:6.2f} {cpu / n:7.1f} "
              f"{frac(1e-8)} {frac(1e-6)} {frac(1e-4)} {frac(1e-3)}  {best}")


if __name__ == "__main__":
    main()
