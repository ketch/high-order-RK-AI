#!/usr/bin/env python3
"""Summarize the per-base logs of run_base.jl and compare with the exact norm orders (norms.jl).
usage: summarize.py NORMSLOG BASELOG...
For each base: T (sum of weight * ord D_*), flag, additional; the place classification on the fibre;
and the control  sum_leaves weight * (w + w'_i) == deg(L) * ord_L(Res_x(C, v_i))  for i = 1, 5
(skipped simple centres have v_1 v_5 != 0, so they contribute 0) and <= for i = 2, 3, 4."""
import re, sys
from fractions import Fraction
# index of each base in norms.jl's list
NORMIDX = {'0': '0', '1': '1', '1/2': '2', '3/2': '3', '5/6': '4', '5/3': '5', '2': '6',
           '3*k^2-3*k-1': '7', '6*k^2-15*k+10': '8', '6*k^2-9*k+1': '9', '9*k^2-23*k+15': '10',
           '18*k^3-39*k^2+25*k-3': '11', 'inf': 'inf'}
DEG = {'3*k^2-3*k-1': 2, '6*k^2-15*k+10': 2, '6*k^2-9*k+1': 2, '9*k^2-23*k+15': 2, '18*k^3-39*k^2+25*k-3': 3}
def basekey(b):
    if b.startswith('108*k^8'): return '12', 8
    if b.startswith('60912*k^8'): return '13', 8
    if b.startswith('81648*k^10'): return '14', 10
    if b.startswith('22009688064*k^16'): return '15', 16
    return NORMIDX[b], DEG.get(b, 1)
ords = {}
for line in open(sys.argv[1]):
    m = re.match(r'ORD R_(\d) base (\S+) (\d+)', line)
    if m: ords[(int(m.group(1)), m.group(2))] = int(m.group(3))
tot = {'T': 0, 'flag': 0, 'add': 0}
for fn in sys.argv[2:]:
    txt = open(fn).read()
    mb = re.search(r'^base (\S+): field degree (\d+)', txt, re.M)
    if not mb: print(fn, 'no base line'); continue
    base = mb.group(1); key, d = basekey(base)
    res = re.search(r'RESULT base \S+: sum ord D_\* >= (\d+), flag charge (\d+), additional >= (\d+) \((.*?)\)', txt)
    targeted = False
    if not res:
        res = re.search(r'RESULT \(targeted\) base \S+: over the centres with v_1 v_5 = 0: sum ord D_\* >= (\d+), flag charge (\d+), additional >= (\d+) \((.*?)\)', txt)
        targeted = True
    if not res: print(base, 'no RESULT'); continue
    T, F, A = map(int, res.groups()[:3])
    sums = [0] * 6
    adm = {}
    for m in re.finditer(r'leaf: weight (\d+) e (\d+) w (\d+) w\' \[([\d, ]+)\] ord D (\d+)(.*?) ord D_\* (\d+) b\(w\'\) (\d+) extra (\d+).*?point: ([^\[]*?)\s+\[', txt):
        wt, e, w = int(m.group(1)), int(m.group(2)), int(m.group(3))
        wn = [int(x) for x in m.group(4).split(',')]
        for i in range(5): sums[i+1] += wt * (w + wn[i])
        a = m.group(10).strip()
        adm[a] = adm.get(a, 0) + wt
    ctl = []
    for i in range(1, 6):
        o = ords.get((i, key))
        if o is None: ctl.append('?'); continue
        rhs = d * o
        ok = (sums[i] == rhs) if (i in (1, 5) and not targeted) else (sums[i] <= rhs)
        ctl.append(f"{sums[i]}{'=' if sums[i]==rhs else '<='}{rhs}{'' if ok else ' FAIL'}")
    if targeted: base = base[:16] + ' (targeted)'
    print(f"{base[:24]:24s} T={T:4d} flag={F:4d} add={A:4d} [{res.group(4)}]  norm control v1..v5: {', '.join(ctl)}")
    print(f"{'':24s} places on the fibre (geometric count by class): {adm}")
    tot['T'] += T; tot['flag'] += F; tot['add'] += A
print('TOTAL', tot)
