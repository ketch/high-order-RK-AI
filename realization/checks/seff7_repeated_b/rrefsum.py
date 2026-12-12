"""Summaries of rrefine.jl outputs (check B of seff7_repeated).
usage: python3 rrefsum.py FILE.sol.rref ...
Per file: refined candidates, genuine / slow / spurious / error, and over the genuine ones: min sd, min rd, min other
gap, max D(1) defect, classical orders, max|A,b| range, how many have the same B-series of stages i and j through
order 6 (sd < 1e-20: would reduce to one stage fewer)."""
import sys, re, collections
for fn in sys.argv[1:]:
    cnt = collections.Counter(); gen = []
    for l in open(fn):
        if ' error ' in l:
            cnt['error'] += 1; continue
        m = re.search(r'\] (genuine|slow|spurious) hist', l)
        cnt[m.group(1)] += 1
        if m.group(1) == 'genuine':
            f = dict(re.findall(r'\b(res|con|gapo|rd|sd|d1|clo|maxAb) ([-0-9.e+]+)', l))
            gen.append({k: float(v) for k, v in f.items()})
    s = '%-22s refined %3d  genuine %3d slow %3d spurious %3d error %d' % (fn.split('/')[-1], sum(cnt.values()),
        cnt['genuine'], cnt['slow'], cnt['spurious'], cnt['error'])
    if gen:
        s += ' | max res %.1e max con %.1e min sd %.2e min rd %.2e min other gap %.2e max D(1) %.1e clo %s maxAb %.1f-%.1f reducible %d' % (
            max(g['res'] for g in gen), max(g['con'] for g in gen), min(g['sd'] for g in gen), min(g['rd'] for g in gen),
            min(g['gapo'] for g in gen), max(g['d1'] for g in gen),
            dict(collections.Counter(int(g['clo']) for g in gen)), min(g['maxAb'] for g in gen),
            max(g['maxAb'] for g in gen), sum(g['sd'] < 1e-20 for g in gen))
    print(s)
