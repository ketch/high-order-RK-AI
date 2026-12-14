"""Collect per-branch results into the endpoint table (own results), with totals.

usage: summarize.py x0 file1.json [file2.json ...]   (later files override earlier ones branch by branch)
Weights: a branch with ramification e (w - x0 = tau^e) and field degree d represents d geometric sheets for a
fixed choice of tau; a tau-order k contributes (d/e) k to the order in w of a norm over the 40 sheets.
Columns: q = ord Q~, l = ord I_L~, r = ord I_R~ (tau-units; '>=' marks a lower bound), mixed = (d/e) min(q, r),
regular = (d/e) min(l, r).
"""
import sys, json
from fractions import Fraction as Fr

x0 = int(sys.argv[1])
res = {}
for fn in sys.argv[2:]:
    if fn.endswith('.log'):   # per-branch JSON lines printed by sheets.py
        objs = [json.loads(L.strip()) for L in open(fn) if L.startswith('   {')]
    else:
        objs = json.load(open(fn))
    for o in objs:
        if 'PERTURBED' in o:
            continue
        res[o['branch']] = o


def fmt(v):
    val, ex = v
    return f'{val}' if ex else f'>={val}'


def short(vec):
    """limit vector: rational part if all coordinates are rational, else 'algebraic (degree d)'."""
    parts = [x.strip('[]').split(', ') for x in vec]
    if all(all(c == '0' for c in p[1:]) for p in parts):
        return '(' + ', '.join(p[0] for p in parts) + ')'
    return 'algebraic'


tot = {'mixed': Fr(0), 'regular': Fr(0), 'q': Fr(0), 'l': Fr(0), 'r': Fr(0), 'sheets': 0}
allexact = {'q': True, 'l': True, 'r': True}
print(f'| branch | e | d | f(0) | g(0) | Q~ | I_L~ | I_R~ | mixed | regular |')
print('|---|---|---|---|---|---|---|---|---|---|')
for b in sorted(res):
    o = res[b]
    e, d = o['E'], o['d']
    q, l, r = o['Q'], o['IL'], o['IR']
    wgt = Fr(d, e)
    mixed = wgt * min(q[0], r[0])
    regular = wgt * min(l[0], r[0])
    # a min is exact as a lower bound statement in any case; flag whether the min itself is exact
    tot['mixed'] += mixed
    tot['regular'] += regular
    tot['q'] += wgt * q[0]
    tot['l'] += wgt * l[0]
    tot['r'] += wgt * r[0]
    tot['sheets'] += d
    for k, v in (('q', q), ('l', l), ('r', r)):
        allexact[k] &= bool(v[1])
    print(f'| {b} | {e} | {d} | {short(o["f0"])} | {short(o["g0"])} | {fmt(q)} | {fmt(l)} | {fmt(r)} | {mixed} | {regular} |')
print()
print('sheets:', tot['sheets'])
print('total mixed (sum (d/e) min(q,r)) >=', tot['mixed'])
print('total regular (sum (d/e) min(l,r)) >=', tot['regular'])
print('single norms: sum (d/e) q', ('=' if allexact['q'] else '>='), tot['q'],
      '; sum (d/e) l', ('=' if allexact['l'] else '>='), tot['l'],
      '; sum (d/e) r', ('=' if allexact['r'] else '>='), tot['r'])
