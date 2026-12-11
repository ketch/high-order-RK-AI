"""Summarize psearch/psearch_w logs: one line per log file with the header fields, number of starts, float64 successes.
Usage: python3 summarize_logs.py LOGFILE [LOGFILE ...]"""
import sys, os
for f in sys.argv[1:]:
    lines = open(f).read().splitlines()
    head = lines[0] if lines and lines[0].startswith('#') else ''
    rows = [l.split() for l in lines if l and not l.startswith('#')]
    n = len(rows); succ = sum(int(r[1]) for r in rows)
    res = sorted(float(r[2]) for r in rows if r[2] != 'NaN')
    done = any(l.startswith('# done') for l in lines)
    print(f"{os.path.basename(f)}: starts {n}{'' if done else ' (running)'}, float64 successes {succ}, "
          f"best residual {res[0] if res else float('nan'):.2e}, median {res[len(res)//2] if res else float('nan'):.2e}")
