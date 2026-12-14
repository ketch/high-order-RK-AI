#!/usr/bin/env python3
"""Summarize the place logs of places.jl: per base and per class, geometric places with positive hull bound
and the sum of the hull bounds (= sum of the exact orders of D_* where computed)."""
import re, sys
from fractions import Fraction

pl = re.compile(r"PLACE weight (\d+) e (\d+) w \[([^\]]*)\] nu\(m\) \[([^\]]*)\] hull-bound (\d+)//(\d+) ord D_\* (\S+) class (\S+)")
tot = {}
allbound_eq = True
print(f"{'base':<62} {'class':<9} {'places>0':>8} {'sum bound':>10} {'sum ord D_*':>11}")
for fn in sys.argv[1:]:
    base = None; per = {}; complete = None
    for line in open(fn):
        if line.startswith("BASE "):
            base = line.split()[1]
        m = pl.search(line)
        if m:
            wt = int(m.group(1)); b = Fraction(int(m.group(5)), int(m.group(6))); od = m.group(7); cls = m.group(8)
            if od != "missing" and Fraction(int(od)) != b:
                allbound_eq = False
                print("  BOUND != ORDER:", line.strip())
            if b > 0 or (od != "missing" and int(od) > 0):
                d = per.setdefault(cls, [0, Fraction(0), 0, True])
                d[0] += wt; d[1] += wt * b
                if od == "missing":
                    d[3] = False
                else:
                    d[2] += wt * int(od)
        if line.startswith("sum of weight*e"):
            complete = line.strip()
    for cls, d in sorted(per.items()):
        print(f"{base:<62} {cls:<9} {d[0]:>8} {str(d[1]):>10} {(d[2] if d[3] else 'n/a'):>11}")
        t = tot.setdefault(cls, [0, Fraction(0)])
        t[0] += d[0]; t[1] += d[1]
    print(f"{'':<62} {complete}")
print("TOTALS by class (geometric places with positive order, sum of hull bounds):")
for cls, t in tot.items():
    print(f"  {cls:<9} {t[0]:>5} {str(t[1]):>8}")
print("grand total:", sum(t[1] for t in tot.values()))
print("hull bound equals exact ord D_* wherever the order was computed:", allbound_eq)
