#!/usr/bin/env python3
"""Control: in each fully expanded base log of o14_qi_Q19_b, the leaves (weight x ramification index) plus the
skipped simple centres (degree x field degree) account for exactly 29 * deg(L) roots of C over the base
(deg(L) = field degree; 29 = x-degree of C, including x = oo)."""
import os, re, sys
sys.path.insert(0, os.path.dirname(__file__))
from hull_table import LEAF
d = sys.argv[1]
for fn in sorted(os.listdir(d)):
    if not fn.endswith('.log') or fn.startswith('norms'):
        continue
    txt = open(os.path.join(d, fn)).read().splitlines()
    m = re.match(r"base (\S+): field degree (\d+)(.*)", txt[0]); base, fdeg, rest = m.group(1), int(m.group(2)), m.group(3)
    leaves = [LEAF.search(l) for l in txt if 'leaf:' in l]
    roots = sum(int(g.group(1)) * int(g.group(2)) for g in leaves)
    skipped = sum(int(re.search(r"simple factor of degree (\d+)", l).group(1)) * fdeg for l in txt if 'simple factor of degree' in l)
    tot = roots + skipped
    tag = 'targeted' if 'targeted' in rest else 'full'
    status = 'ok' if tot == 29 * fdeg else ('partial (targeted)' if tag == 'targeted' else 'MISMATCH')
    print(f"{base[:30]:30s} {tag:8s} leaves {roots:4d} + skipped simple {skipped:4d} = {tot:4d}; 29 deg L = {29*fdeg:4d}: {status}")
    assert tag == 'targeted' or tot == 29 * fdeg
