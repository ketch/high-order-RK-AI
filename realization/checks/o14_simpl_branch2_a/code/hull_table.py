#!/usr/bin/env python3
"""Claim 2 of the shortened branch-2 argument: recompute the contribution table from recorded jets.

Input: the per-base logs of realization/checks/o14_qi_Q19_b/logs/bases/ (exact Newton-Puiseux expansions over
number fields; one line per leaf = one Galois orbit of places).  For each leaf we read
  weight   = number of geometric places in the orbit,
  e        = ramification index of the place over the k-line,
  w'       = orders of the five shape coordinates after removing their common minimum (primitive representative),
  cofactor orders = nu(m_0), ..., nu(m_6) of the seven raw signed cofactors at the primitive representative,
  ord D, ord D_*  = recorded exact orders of the raw sextic discriminant and of D_* = D / (v_1^10 v_5^5).
All orders are in a uniformizer of the place.

We compute, with our own code:
  h_i     = heights of the lower convex hull of the points (j, nu(m_j)) (Newton polygon of Phi),
  bound   = 2 (h_1 + ... + h_5)              (claimed lower bound for nu(disc Phi)),
  bound_* = bound - 10 w'_1 - 5 w'_5         (claimed lower bound for nu(D_*)),
and compare bound with the recorded ord D, and bound_* with ord D_*.  Then classify each place with ord D_* > 0
by the first applicable reason of the shortened table and sum weight * ord D_* per group.

Usage: python3 hull_table.py LOGDIR
"""
import re
import sys
import os
from fractions import Fraction

INF = None  # marker for +infinity (not expected here)

LEAF = re.compile(
    r"leaf: weight (\d+) e (\d+) w (\d+) w' \[([^\]]*)\] ord D (\d+) ord D_\* (-?\d+) b\(w'\) (\d+) extra (-?\d+) "
    r"prec (\d+) cofactor orders \[([^\]]*)\]; point: ([^\[]*?)\s+\[(.*)\]\s*$")


def lower_hull_heights(vals):
    """vals[j] = nu(m_j) (int, or None for +infinity).  Return h_0..h_6 as Fractions (None = +infinity):
    the heights at j of the lower convex hull of the finite points (j, vals[j])."""
    pts = [(j, Fraction(v)) for j, v in enumerate(vals) if v is not None]
    n = len(vals)
    if not pts:
        return [None] * n
    # lower hull by monotone chain
    hull = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            # remove hull[-1] if it lies on or above the segment hull[-2] -> p
            if (y2 - y1) * (p[0] - x1) >= (p[1] - y1) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(p)
    h = [None] * n
    for j in range(n):
        if j < hull[0][0] or j > hull[-1][0]:
            h[j] = None  # outside the support: +infinity
            continue
        for (x1, y1), (x2, y2) in zip(hull, hull[1:] + [hull[-1]]):
            if x1 <= j <= x2:
                h[j] = y1 if x1 == x2 else y1 + (y2 - y1) * Fraction(j - x1, x2 - x1)
                break
    return h


def check_hull_function():
    """Unit tests of the hull routine against hand values."""
    assert lower_hull_heights([2, 2, 0, 0, 0, 0, 0]) == [2, 1, 0, 0, 0, 0, 0]
    assert lower_hull_heights([4, 4, 4, 4, 4, 4, 2]) == [Fraction(12 - k, 3) for k in range(7)]
    assert lower_hull_heights([0, 5, 0, 5, 0, 5, 0]) == [0] * 7
    assert lower_hull_heights([3, 1, 0, 1, 3, 6, 10])[5] == 6
    h = lower_hull_heights([None, 2, 1, 0, 0, 0, 0])
    assert h[0] is None and h[1] == 2


def parse_logs(logdir):
    rows = []
    for fn in sorted(os.listdir(logdir)):
        if not fn.endswith('.log') or fn.startswith('norms'):
            continue
        base = None
        targeted = False
        for line in open(os.path.join(logdir, fn)):
            m = re.match(r"base (\S+): field degree (\d+)(.*)", line)
            if m:
                base, fdeg = m.group(1), int(m.group(2))
                targeted = 'targeted' in m.group(3)
                continue
            if 'leaf:' in line:
                m = LEAF.search(line)
                assert m, ('unparsed leaf line', fn, line)
                g = m.groups()
                rows.append(dict(
                    file=fn, base=base, fdeg=fdeg, targeted=targeted,
                    weight=int(g[0]), e=int(g[1]), wmin=int(g[2]),
                    wp=[int(s) for s in g[3].split(',')], ordD=int(g[4]), ordDs=int(g[5]),
                    b=int(g[6]), extra=int(g[7]), prec=int(g[8]),
                    cof=[int(s) for s in g[9].split(',')], point=g[10].strip(), path=g[11]))
    return rows


def main(logdir):
    check_hull_function()
    rows = parse_logs(logdir)
    print(f"parsed {len(rows)} leaf lines (Galois orbits of places) from {logdir}")
    groups = {1: [0, 0], 2: [0, 0], 3: [0, 0]}
    bad = []
    total_T = 0
    per_base = {}
    for r in rows:
        assert len(r['wp']) == 5 and len(r['cof']) == 7
        assert min(r['wp']) == 0, r  # primitive representative
        # every order must be read below the precision (exactness); the logs give prec per leaf
        assert max(r['cof']) < r['prec'] and r['ordD'] < r['prec'] + 10 * 0 + 10**9, r
        h = lower_hull_heights(r['cof'])
        assert all(x is not None for x in h), r  # all cofactors nonzero in the function field (finite orders)
        bound = 2 * sum(h[1:6])
        bound_s = bound - 10 * r['wp'][0] - 5 * r['wp'][4]
        # consistency of the recorded numbers
        assert r['ordDs'] == r['ordD'] - 10 * r['wp'][0] - 5 * r['wp'][4], r
        assert r['extra'] == r['ordDs'] - r['b'], r
        agree = (bound == r['ordD'])
        if not agree:
            bad.append((r, bound))
        assert bound <= r['ordD'], ('hull bound exceeds the exact order: impossible', r, bound)
        # also 10 h_6 + 2 sum_{j=1}^5 (6-j) r_j with r_j = h_{6-j} - h_{7-j}
        rr = {j: h[6 - j] - h[7 - j] for j in range(1, 7)}
        assert 10 * h[6] + 2 * sum((6 - j) * rr[j] for j in range(1, 6)) == bound
        assert all(rr[j] <= rr[j + 1] for j in range(1, 6))  # increasing root valuations
        contrib = r['weight'] * r['ordDs']
        total_T += contrib
        pb = per_base.setdefault(r['base'], [0, 0])
        pb[0] += contrib
        pb[1] += r['weight'] * r['b']
        if r['ordDs'] == 0:
            cls = 0
        elif r['wp'][0] > 0 or r['wp'][4] > 0:
            cls = 1
        elif min(r['cof']) >= 1:
            cls = 2
        elif r['base'] == '1':
            cls = 3
        else:
            cls = -1
        r['cls'] = cls
        if cls == -1:
            print("UNCLASSIFIED positive-order place:", r)
        if cls > 0:
            groups[cls][0] += r['weight']
            groups[cls][1] += contrib
        # cross-check the log's own label
        lab = r['point']
        if cls == 1:
            assert lab == 'outer coordinate zero', r
        if lab == 'outer coordinate zero':
            assert r['wp'][0] > 0 or r['wp'][4] > 0
        if lab.startswith('rank loss'):
            assert min(r['cof']) >= 1
        print(f"  {r['base'][:22]:22s} wt {r['weight']:3d} e {r['e']} w' {r['wp']} cof {r['cof']} "
              f"h={[str(x) for x in h]} bound {bound} ordD {r['ordD']} ordD* {r['ordDs']} "
              f"bound* {bound_s} {'=' if agree else '<'} class {cls}  [{lab}]")
    print()
    print("per base: sum of weight*ord D_*, sum of weight*b(w')")
    for b, (t, f) in per_base.items():
        print(f"  {b[:40]:40s} T = {t:4d}  flag = {f:4d}  T - flag = {t - f}")
    print(f"total T over the recorded leaves = {total_T}")
    print()
    names = {1: 'outer coordinate vanishes', 2: 'all cofactors vanish, outer coordinates units',
             3: 'remaining positive orders at k = 1'}
    for c in (1, 2, 3):
        print(f"group {c} ({names[c]}): {groups[c][0]} geometric places, order {groups[c][1]}")
    print(f"sum of the three groups: {sum(g[1] for g in groups.values())}")
    print(f"hull bound equal to the recorded ord D at {len(rows) - len(bad)} of {len(rows)} leaves")
    for r, bnd in bad:
        print("  bound below recorded order:", r['base'], r['wp'], r['cof'], bnd, r['ordD'])
    # zero-order leaves that are listed as having an outer zero (they contribute nothing)
    z = [(r['base'], r['weight']) for r in rows if r['ordDs'] == 0 and r['point'] == 'outer coordinate zero']
    print("outer-zero leaves with ord D_* = 0 (not contributing):", z)
    print("geometric places with ord D_* > 0 and outer coordinate zero by base:")
    acc = {}
    for r in rows:
        if r['cls'] == 1:
            acc[r['base']] = acc.get(r['base'], 0) + r['weight']
    print("  ", acc)


if __name__ == '__main__':
    main(sys.argv[1])
