"""Summarize /usr/bin/time -v output of the per-prime height logs: user time, wall time, peak RSS (ours).
usage: python3 job_stats.py LOG..."""
import sys, re, statistics as st
U, E, M, bad = [], [], [], []
for f in sys.argv[1:]:
    s = open(f).read()
    if "Exit status: 0" not in s or "canonical rows pass training controls" not in s:
        bad.append(f); continue
    U.append(float(re.search(r"User time \(seconds\): ([\d.]+)", s).group(1)))
    w = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", s).group(1).split(":")
    E.append(sum(float(x) * 60 ** i for i, x in enumerate(reversed(w))))
    M.append(int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", s).group(1)))
def d(a): return f"min {min(a):.1f} median {st.median(a):.1f} max {max(a):.1f} sum {sum(a):.0f}"
print("jobs ok", len(U), "not ok", len(bad), bad[:5])
print("user s:", d(U)); print("wall s:", d(E)); print("peak RSS MiB:", d([m / 1024 for m in M]))
