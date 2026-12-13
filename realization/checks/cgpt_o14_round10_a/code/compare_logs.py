"""Compare a rerun log of round 10 with ChatGPT's checks.log, ignoring timings, versions and /usr/bin/time output."""
import re, sys
def norm(path):
    out = []
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('\t') or line.startswith('===') or line.startswith('[X] Round 10'):
            continue
        if re.match(r'^\d+\.\d+\.\d+ \(', line) or line in ('3.6.0',):
            continue
        if line.startswith('curveq ') or line.startswith('iib '):
            out.append(line); continue
        line = re.sub(r' elapsed [0-9.e-]+', ' elapsed T', line)
        line = re.sub(r'^(done \S+ \d+) [0-9.e-]+$', r'\1 T', line)
        if line.startswith('run '):
            continue
        out.append(line)
    return out
a, b = norm(sys.argv[1]), norm(sys.argv[2])
# digests appear once per target in the rerun, once in checks.log: compare as sets
da = [l for l in a if l.startswith(('curveq ', 'iib '))]
db = [l for l in b if l.startswith(('curveq ', 'iib '))]
assert set(da) == set(db), (set(da), set(db))
a = [l for l in a if not l.startswith(('curveq ', 'iib '))]
b = [l for l in b if not l.startswith(('curveq ', 'iib '))]
print('digest lines', sorted(set(da)))
print('lines compared', len(a), len(b))
diff = [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y]
for d in diff[:20]:
    print('DIFF', d)
print('identical' if not diff and len(a) == len(b) else 'DIFFERENT')
