"""Tables N(g,h) from closed formulas (check B of block_count), for the asymptotic check of NOTES 3.2:
  hand:  N = g^2 + gh + 3g + 2h + 1   (the per-level bound of 3.2(a) for distinct nodes)
  lead:  N = g^2 + gh                  (leading part only)
usage: python3 gen_formula_table.py hand|lead S OUT"""
import sys
kind, S, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
f = {'hand': lambda g, h: g*g + g*h + 3*g + 2*h + 1, 'lead': lambda g, h: g*g + g*h}[kind]
with open(out, 'x') as fh:
    for tot in range(2, S + 1):
        for g in range(1, tot):
            fh.write(f"{g} {tot-g} {f(g, tot-g)}\n")
