"""Independent recount of the eo7r.jl logs of seff7_repeated (check A, 2026-12-12).
Usage: python3 recount.py RUNDIR   (RUNDIR = the workstation folder rk_seff7_rep/runs; read only)
Own parser (not progress.py). For each log: header count, start lines, error lines, whether the start indices are
1..N without gaps or repeats, candidates (res < 1e-10, recomputed from res, compared with the ok flag and with the
.sol file), best res with its gap/maxAb/imAb, end points with res < 1e-6; then totals per category, per pair, the
closest-pair statistics of end points with res < 1e-6, and the filtered best residuals quoted in NOTES.md 4."""
import sys, os, glob, re
from collections import Counter, defaultdict

d = sys.argv[1]
runs = {}
for fn in sorted(glob.glob(os.path.join(d, '*.log'))):
    name = os.path.basename(fn)[:-4]
    hdr = []; rows = []; errs = 0; other = 0
    for l in open(fn):
        if l.startswith('# eo7'):
            hdr.append(l); continue
        w = l.split()
        if not w:
            continue
        if w[0] == 'start' and len(w) > 2 and w[2] == 'error':
            errs += 1; continue
        if w[0] == 'start' and 'res' in w:
            kv = {w[i]: w[i + 1] for i in range(2, len(w) - 1, 2)}
            kv['k'] = int(w[1]); rows.append(kv); continue
        other += 1
    h = hdr[0]
    rep = re.search(r'rep=(\d),(\d)', h)
    mode = re.search(r'mode=(\w+)', h).group(1)
    cplx = 'cplx=1' in h
    s = int(re.search(r' s=(\d+)', h).group(1))
    ks = [r['k'] for r in rows]
    contiguous = ks == list(range(1, len(ks) + 1))
    res = [float(r['res']) for r in rows]
    cand = sum(1 for x in res if x < 1e-10)
    okflag = sum(1 for r in rows if r['ok'] == '1')
    solf = fn[:-4] + '.sol'
    nsol = 0
    if os.path.exists(solf):
        nsol = sum(1 for l in open(solf) if l.strip() and not l.startswith('#'))
    kb = min(range(len(rows)), key=lambda i: res[i])
    runs[name] = dict(s=s, pair=(int(rep.group(1)), int(rep.group(2))), mode=mode, cplx=cplx, nhdr=len(hdr), n=len(rows),
                      errs=errs, other=other, contiguous=contiguous, cand=cand, okflag=okflag, nsol=nsol,
                      best=res[kb], bgap=float(rows[kb]['gap']), bmax=float(rows[kb]['maxAb']),
                      bim=float(rows[kb]['imAb']), bpair=rows[kb]['pair'], r6=sum(1 for x in res if x < 1e-6),
                      rows=rows, cpu=sum(float(r['time']) for r in rows))

print('%-7s %2s %-5s %-4s %4s %6s %4s %4s %4s %4s %9s %9s %9s %9s %5s %6s %4s' % (
    'run', 's', 'pair', 'mode', 'cplx', 'starts', 'err', 'hdr', 'cont', 'cand', 'ok/sol', 'best', 'gap', 'maxAb', 'bpair',
    'r<1e-6', 'oth'))
for k, r in runs.items():
    print('%-7s %2d %d,%d   %-4s %4d %6d %4d %4d %4d %4d %4d/%-4d %9.2e %9.2e %9.2e %5s %6d %4d' % (
        k, r['s'], *r['pair'], r['mode'], r['cplx'], r['n'], r['errs'], r['nhdr'], r['contiguous'], r['cand'], r['okflag'],
        r['nsol'], r['best'], r['bgap'], r['bmax'], r['bpair'], r['r6'], r['other']))

main = {k: r for k, r in runs.items() if r['s'] == 7}
print('\n(7,7) runs:', len(main), ' controls:', len(runs) - len(main))
cats = defaultdict(lambda: [0, 0, 0])
for k, r in main.items():
    c = ('complex' if r['cplx'] else 'real') + ' ' + r['mode']
    cats[c][0] += r['n']; cats[c][1] += r['cand']; cats[c][2] += 1
for c in sorted(cats):
    print('%-14s starts %6d candidates %d runs %d' % (c, *cats[c]))
print('total starts', sum(r['n'] for r in main.values()), 'candidates', sum(r['cand'] for r in main.values()),
      'errors', sum(r['errs'] for r in main.values()))
pairs = sorted({r['pair'] for r in main.values()})
print('pairs:', len(pairs), ' d1 pairs:', sorted({r['pair'] for r in main.values() if r['mode'] == 'd1'}))
print('\nper pair: best res over the runs of the pair, its gap, starts pooled')
for p in pairs:
    rr = [r for r in main.values() if r['pair'] == p]
    b = min(rr, key=lambda r: r['best'])
    print('(%d,%d) best %.2e gap %.2e starts %6d runs %d' % (*p, b['best'], b['bgap'], sum(r['n'] for r in rr), len(rr)))

# closest other pair among end points with res < 1e-6
cp = Counter(); n6 = 0
for r in main.values():
    for x in r['rows']:
        if float(x['res']) < 1e-6:
            n6 += 1; cp[x['pair']] += 1
print('\n(7,7) end points with res < 1e-6:', n6, ' closest other pair (log field pair = gi gj):', cp.most_common(8))
# filtered best
best1 = best2 = (1.0, None)
nf = 0
for k, r in main.items():
    for x in r['rows']:
        g = float(x['gap']); m = float(x['maxAb']); v = float(x['res'])
        if g > 1.05e-3 and m < 95:
            nf += 1
            if v < best1[0]:
                best1 = (v, (k, x['k'], g, x['pair']))
        if g >= 3e-3 and v < best2[0]:
            best2 = (v, (k, x['k'], g, x['pair']))
print('end points with gap > 1.05e-3 and maxAb < 95:', nf, ' best', best1)
print('best with gap >= 3e-3 (no maxAb filter):', best2)
# best complex end points at (1,3), (2,3): imaginary parts
for nm in ['Y13d', 'Y13f', 'Y23d', 'Y23f', 'S13d', 'S13f', 'S23d', 'S23f']:
    r = runs[nm]
    print('%s best %.4e gap %.3e maxAb %.4e imAb %.2e  cpu/start %.2f s' % (nm, r['best'], r['bgap'], r['bmax'], r['bim'],
          r['cpu'] / r['n']))
