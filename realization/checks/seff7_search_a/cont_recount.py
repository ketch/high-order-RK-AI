"""Checker A: recount of summary/cont_k8.txt (b_8 -> 0 continuation end points) and cross-check against the
path files cont/*_k8.path. Usage: python3 cont_recount.py cont_k8.txt CONTDIR"""
import sys, os, glob
rows = []
for l in open(sys.argv[1]):
    if l.startswith('#'):
        continue
    w = l.split()
    if w[1] == '0':
        rows.append((w[0], None)); continue
    rows.append((w[0], dict(steps=int(w[1]), t=float(w[2]), res=float(w[3]), gap=float(w[4]), mab=float(w[5]), c2=float(w[6]))))
print('paths', len(rows), ' from stored', sum(not r[0].startswith('K') for r in rows), ' from controls', sum(r[0].startswith('K') for r in rows))
print('no accepted step:', [r[0] for r in rows if r[1] is None])
ok = [r for r in rows if r[1]]
lt01 = [r for r in ok if r[1]['t'] < 0.1]
print('t < 0.1:', len(lt01), ' min t %.2e' % min(r[1]['t'] for r in ok))
for r in sorted(lt01, key=lambda r: r[1]['mab']):
    print('   %-28s t %.3e max|A,b| %.3e gap %.2e' % (r[0], r[1]['t'], r[1]['mab'], r[1]['gap']))
print('t < 0.5:', len(ok and [r for r in ok if r[1]['t'] < 0.5]))
print('t < 0.1 and max|A,b| < 1e3:', [r[0] for r in lt01 if r[1]['mab'] < 1e3])
print('t > 0.9:', sum(r[1]['t'] > 0.9 for r in ok))
# path files: last accepted line equals the summary row
cd = sys.argv[2]; bad = 0
for name, d in ok:
    lines = [l for l in open(os.path.join(cd, name + '_k8.path')) if not l.startswith('#')]
    w = lines[-1].split()
    if abs(float(w[0]) - d['t']) > 1e-6 * max(1, d['t']) or len(lines) != d['steps']:
        bad += 1; print('mismatch', name, w[:2], d['t'], len(lines), d['steps'])
    if name == 'K6.sol.line48':
        print('K6.sol.line48 path tail:'); [print('   ', x.strip()) for x in lines[-6:]]
print('path-file mismatches:', bad)
