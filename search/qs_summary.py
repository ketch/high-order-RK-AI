"""Summarize qs_search.py logs: per design, starts, successes (max order residual < 1e-10), near-misses,
mean seconds per start, and CPU seconds per success.

Usage: python3 qs_summary.py outdir
"""
import collections
import glob
import os
import re
import sys


def main():
    outdir = sys.argv[1]
    stats = collections.defaultdict(lambda: [0, 0, 0, 0.0, 0])
    for f in glob.glob(os.path.join(outdir, "log_*_seed*.txt")):
        name = re.match(r"log_(.*)_seed\d+(?:_k\d+-\d+)?\.txt", os.path.basename(f)).group(1)
        st = stats[name]
        for line in open(f):
            if line.startswith("#"):
                continue
            f = line.split()
            if f[1] == "CHOLFAIL":
                st[0] += 1
                st[3] += float(f[2])
                continue
            k, ro, rd, mc, nfev, sec = f
            st[0] += 1
            st[1] += float(ro) < 1e-10
            st[2] += float(ro) < 1e-6
            st[3] += float(sec)
            st[4] += int(nfev) >= 3000
    print(f"{'design':34s} {'starts':>6s} {'succ':>5s} {'<1e-6':>6s} {'s/start':>8s} {'CPU s/succ':>10s} {'hit cap':>7s}")
    for name in sorted(stats):
        n, s, m, t, cap = stats[name]
        per = f"{t / s:.0f}" if s else "-"
        print(f"{name:34s} {n:6d} {s:5d} {m:6d} {t / max(n, 1):8.1f} {per:>10s} {cap:7d}")


if __name__ == "__main__":
    main()
