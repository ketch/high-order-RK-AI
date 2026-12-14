#!/usr/bin/env python3
"""Counted places (ord D_* > 0, from the o14_qi_Q19_b logs) by group and by whether the whole shape vector
vanishes at the underlying point (common minimum order w > 0).  Usage: python3 wpositive.py LOGDIR"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from hull_table import parse_logs
rows = parse_logs(sys.argv[1])
acc = {}
for r in rows:
    if r['ordDs'] > 0:
        cls = 1 if (r['wp'][0] > 0 or r['wp'][4] > 0) else (2 if min(r['cof']) >= 1 else 3)
        key = (cls, r['wmin'] > 0)
        a = acc.setdefault(key, [0, 0, set()]); a[0] += r['weight']; a[1] += r['weight'] * r['ordDs']; a[2].add(r['base'][:12])
print("counted places by (group, whole shape vector vanishes at the point (w > 0)): places, order, bases")
for k in sorted(acc):
    print(k, acc[k][0], acc[k][1], sorted(acc[k][2]))
