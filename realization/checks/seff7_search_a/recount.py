"""Checker A (seff7_search): independent recount of the eo7.jl logs (own parser, not summarize.py / gapbins.py).
Usage: python3 recount.py RUNDIR > recount.txt
Per log: header settings, number of 'start' lines, numbering check (1..n without gaps or repeats), ok flags,
res < 1e-10 count, best res and its gap, CPU seconds, return codes, starts that used all iterations, starts with
res < 1e-6 / 1e-8, end points at the gap barrier (gap < 1.05 delta), and the per-setting pooled tables."""
import sys, os, re, glob, math
from collections import Counter

rd = sys.argv[1]


def parse(fn):
    head = open(fn).readline().strip()
    kv = dict(re.findall(r'(\w+)=(\S+)', head))
    rows = []
    for l in open(fn):
        if not l.startswith('start '):
            continue
        w = l.split()
        d = {'k': int(w[1])}
        i = 2
        while i + 1 < len(w):
            d[w[i]] = w[i + 1]
            i += 2
        d['rc'] = w[-1]
        rows.append(d)
    return kv, rows


logs = sorted(glob.glob(os.path.join(rd, '*.log')))
info = {}
print('%-6s %-58s %7s %4s %5s %9s %9s %8s %7s %7s %7s %7s' % ('run', 'setting', 'starts', 'ok', 'r<-10', 'best',
      'bestgap', 'cpu_h', 'maxit%', 'r<1e-6', 'r<1e-8', 'atbar'))
for fn in logs:
    name = os.path.basename(fn)[:-4]
    kv, rows = parse(fn)
    ks = [d['k'] for d in rows]
    numbering_ok = ks == list(range(1, len(ks) + 1))
    res = [float(d['res']) for d in rows]
    okf = sum(d['ok'] == '1' for d in rows)
    r10 = sum(r < 1e-10 for r in res)
    assert okf == r10, (name, okf, r10)
    j = min(range(len(res)), key=lambda i: res[i])
    cpu = sum(float(d['time']) for d in rows) / 3600
    maxit = int(kv.get('maxit', 2000))
    hom = int(kv.get('hom', 0))
    full_steps = sum(int(d['steps']) >= maxit for d in rows)
    delta = float(kv.get('delta', 0))
    atbar = sum(delta > 0 and float(d['gap']) < 1.05 * delta for d in rows)
    setting = 's%s %s%s d%s R%s %s isc%s mi%s%s%s' % (kv['s'], kv.get('mode', 'full'), ' cplx' if kv.get('cplx') == '1' else '',
              kv.get('delta', '-'), kv.get('R', '-'), kv.get('nodes', 'normal') if 'start' not in kv else kv['start'].split('/')[-1],
              kv.get('isc', '1'), maxit, (' hom%d' % hom) if hom else '', (' noise%s' % kv['noise']) if 'noise' in kv else '')
    info[name] = dict(kv=kv, rows=rows, n=len(rows), ok=okf, cpu=cpu)
    print('%-6s %-58s %7d %4d %5d %9.2e %9.2e %8.3f %6.1f%% %7d %7d %7d %s' % (name, setting, len(rows), okf, r10, res[j],
          float(rows[j]['gap']), cpu, 100 * full_steps / len(rows), sum(r < 1e-6 for r in res), sum(r < 1e-8 for r in res),
          atbar, '' if numbering_ok else 'NUMBERING-PROBLEM'))
    rcs = Counter(d['rc'] for d in rows)
    print('       return codes:', dict(rcs))


def tot(names):
    return sum(info[n]['n'] for n in names if n in info)


print()
groups = {
    'calibration (7,7) M1-M6': ['M1', 'M2', 'M3', 'M4', 'M5', 'M6'],
    'main (7,7) A1-A4': ['A1', 'A2', 'A3', 'A4'],
    'main (7,7) all': ['A1', 'A2', 'A3', 'A4', 'B1', 'C1', 'D1', 'E1'],
    'G1-G3': ['G1', 'G2', 'G3'],
    'X1': ['X1_%d' % i for i in range(1, 9)],
    'X2': ['X2_6', 'X2_7'],
    'X3': ['X3_1', 'X3_2'],
}
for g, names in groups.items():
    print('%-28s starts %7d  candidates %d' % (g, tot(names), sum(info[n]['ok'] for n in names if n in info)))
real = groups['calibration (7,7) M1-M6'] + groups['main (7,7) all'] + groups['G1-G3']
cx = groups['X1'] + groups['X2'] + groups['X3']
print('real (7,7) total starts', tot(real), ' complex (7,7) total', tot(cx))
print('real (7,7) starts in mode d1:', sum(info[n]['n'] for n in real if info[n]['kv'].get('mode') == 'd1'),
      ' mode full:', sum(info[n]['n'] for n in real if info[n]['kv'].get('mode', 'full') == 'full'),
      ' without gap barrier:', sum(info[n]['n'] for n in real if 'delta' not in info[n]['kv']))
print('complex (7,7) starts in mode d1:', sum(info[n]['n'] for n in cx if info[n]['kv'].get('mode') == 'd1'),
      ' mode full:', sum(info[n]['n'] for n in cx if info[n]['kv'].get('mode', 'full') == 'full'))
