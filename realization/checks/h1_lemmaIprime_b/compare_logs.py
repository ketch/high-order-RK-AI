"""Compare my exact family logs (fam_x.py) with the note's (h1_lemmaIprime/logs/fx_*.log) line by line.
usage: python3 -B compare_logs.py MINE THEIRS"""
import sys, re
pat = re.compile(r'k=(\d+) x=(\d+) b=(\d+) HJ=(\d) wt=(\d+) levels=(\[[^\]]*\]) rankW=(\d+)')
def load(fn):
    out = []
    for l in open(fn):
        if l.startswith('#') or l.startswith('  basis'): continue
        m = pat.search(l)
        if m: out.append((m.groups(), l.split(' | ')[-1].strip()))
    return out
A, B = load(sys.argv[1]), load(sys.argv[2])
n = min(len(A), len(B)); diff = 0; descdiff = 0
for (a, da), (b, db) in zip(A[:n], B[:n]):
    if da != db: descdiff += 1
    if a != b:
        diff += 1; print('DIFF mine', a, da, '| theirs', b, db)
print('%s: mine %d lines, theirs %d lines, compared %d, description mismatches %d, value mismatches %d' % (sys.argv[1].split('/')[-1], len(A), len(B), n, descdiff, diff))
