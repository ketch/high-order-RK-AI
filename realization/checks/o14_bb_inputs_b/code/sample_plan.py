"""Checker B (o14_bb_inputs_b), item 3: the fibre sample.  Per source: 45 indices evenly spaced over the full
verified range (Ib 0..3879, IIa 0..3809) and the 10 largest indices; assigned round-robin (by decreasing index)
to the workers.  usage: python3 sample_plan.py NWORKERS  -> prints one line per worker: STATE comma-list"""
import sys
nw = int(sys.argv[1])
jobs = []
for st, top in (("Ib", 3879), ("IIa", 3809)):
    idx = sorted(set([round(k * top / 44) for k in range(45)] + list(range(top - 9, top + 1))))
    jobs += [(st, i) for i in idx]
jobs.sort(key=lambda x: -x[1])
work = [[] for _ in range(nw)]
for k, j in enumerate(jobs):
    work[k % nw].append(j)
for w in work:
    for st in ("Ib", "IIa"):
        ii = [str(i) for s, i in w if s == st]
        if ii:
            print(st, ",".join(ii))
