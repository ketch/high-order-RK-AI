"""Summarize the LM calibration arms (W, U, Wc, Uc) written by search.py.

Usage: python3 summarize_cal.py DIR      (DIR holds out_W, out_U, out_Wc, out_Uc)
Per arm and case: starts, successes (max weighted residual < 1e-10), capped starts,
total CPU seconds, and seconds per success. The paired column counts starts (same seed and
start index) that succeed in that arm but not in W.
"""
import glob
import os
import sys


def read(path):
    rows = {}
    for f in glob.glob(path):
        seed = int(f.rsplit("seed", 1)[1].split(".")[0])
        for line in open(f):
            if line.startswith("#"):
                continue
            w = line.split()
            k, mx, sec = int(w[0]), float(w[2]), float(w[4])
            rows[(seed, k)] = (mx < 1e-10, "CAPPED" in line, sec)
    return rows


def main():
    d = sys.argv[1]
    print("| case (p, s) | arm | starts | successes | capped | CPU s | CPU s per success | successes not in W | W successes lost |")
    print("|---|---|---|---|---|---|---|---|---|")
    for s, p in [(7, 6), (9, 7), (11, 8)]:
        base = read(os.path.join(d, "out_W", f"log_s{s}_p{p}_*.txt"))
        for arm in ["W", "U", "Wc", "Uc"]:
            r = read(os.path.join(d, f"out_{arm}", f"log_s{s}_p{p}_*.txt"))
            if not r:
                continue
            n = len(r)
            ok = sum(v[0] for v in r.values())
            cap = sum(v[1] for v in r.values())
            t = sum(v[2] for v in r.values())
            common = set(r) & set(base)
            gained = sum(1 for key in common if r[key][0] and not base[key][0])
            lost = sum(1 for key in common if base[key][0] and not r[key][0])
            per = f"{t / ok:.0f}" if ok else "-"
            print(f"| ({p}, {s}) | {arm} | {n} | {ok} | {cap} | {t:.0f} | {per} | {gained} | {lost} |")


if __name__ == "__main__":
    main()
