"""Coverage of the 41 systems of NOTES.md Section 2 from msolve summary logs.
A system X is settled (empty modulo the prime) if X, zX (with inequations), or all four rank-split cases rX{a,b}{a,b}
have reduced Groebner basis [1]; a split case may instead be settled by fX.. (same flags, all trees).  Usage: python3 status8.py summary_<prime>.log"""
import sys, re
res = {}
for line in open(sys.argv[1]):
    m = re.match(r'(\S+)_(\d+) rc=(\d+) time=(\d+)s', line)
    if not m:
        continue
    name, rc, t = m.group(1), int(m.group(3)), int(m.group(4))
    empty = rc == 0 and 'length of basis: 1 element' in line and '[1]' in line
    nonempty = rc == 0 and not empty
    res[name] = ('EMPTY' if empty else 'NONEMPTY' if nonempty else f'rc={rc}', t)
base = [f'N{i}7' for i in range(1, 7)] + [f'S{i}7' for i in range(1, 7)] + \
       [f'E{i}{j}' for i in range(1, 7) for j in range(i + 1, 7)] + \
       [f'SE{i}{j}' for i in range(1, 7) for j in range(i + 1, 7) if (i, j) != (1, 2)]
nset = 0
for X in base:
    variants = {k: v for k, v in res.items() if k == X or k == 'z' + X or re.fullmatch('[rf]' + X + '[ab][ab]', k) or re.fullmatch('[st]' + X + '(K1|K17|k[0-9])[ab][ab]', k)}
    emp = lambda k: res.get(k, ('',))[0] == 'EMPTY'
    def sub(X, ab):
        # N_i7 split by the class of c_1 (sN..K1, sN..k7, sN..k<k>), NOTES.md Section 3
        m = re.fullmatch(r'N(\d)7', X)
        if not m:
            return False
        if m.group(1) == '1':        # N17 split: class {1,7} only (K17), or c_k = c_1 for k = 2..6
            names = [f'tN17K17{ab}'] + [f'tN17k{k}{ab}' for k in range(2, 7)]
            return all(emp(nm) for nm in names)
        i = int(m.group(1))
        names = [f'sN{i}7K1{ab}', f'sN{i}7k7{ab}'] + [f'sN{i}7k{k}{ab}' for k in range(2, 7) if k != i]
        return all(emp(nm) for nm in names)
    split = [emp(f'r{X}{a}{b}') or emp(f'f{X}{a}{b}') or sub(X, a + b) for a in 'ab' for b in 'ab']
    settled = any(emp(k) for k in (X, 'z' + X)) or all(split)
    bad = [k for k, v in variants.items() if v[0] == 'NONEMPTY']
    nset += settled
    print(f'{X:6s} {"settled" if settled else "OPEN   "} ' + ' '.join(f'{k}:{v[0]}({v[1]}s)' for k, v in sorted(variants.items()))
          + (f'  NONEMPTY: {bad}' if bad else ''))
print(f'{nset} of {len(base)} settled')

# With a second argument (queue file of all jobs run), write the cheapest settling set of jobs as a queue for another
# prime: python3 status8.py summary.log alljobs.txt out_queue.txt
if len(sys.argv) > 3:
    jobs = {}
    for fn in sys.argv[2].split(','):
        for line in open(fn):
            if line.strip():
                jobs[line.split()[0]] = line.strip()
    t = lambda k: res[k][1] if k in res and res[k][0] == 'EMPTY' else None
    out = []
    for X in base:
        opts = []
        for k in (X, 'z' + X):
            if t(k) is not None:
                opts.append(([k], t(k)))
        cases = []
        for a in 'ab':
            for b in 'ab':
                ab = a + b
                alts = []
                for k in (f'r{X}{ab}', f'f{X}{ab}'):
                    if t(k) is not None:
                        alts.append(([k], t(k)))
                m = re.fullmatch(r'N(\d)7', X)
                if m:
                    i = int(m.group(1))
                    names = ([f'tN17K17{ab}'] + [f'tN17k{k}{ab}' for k in range(2, 7)]) if i == 1 else \
                        ([f'sN{i}7K1{ab}', f'sN{i}7k7{ab}'] + [f'sN{i}7k{k}{ab}' for k in range(2, 7) if k != i])
                    if all(t(nm) is not None for nm in names):
                        alts.append((names, sum(t(nm) for nm in names)))
                cases.append(min(alts, key=lambda z: z[1]) if alts else None)
        if all(cases):
            opts.append(([k for c in cases for k in c[0]], sum(c[1] for c in cases)))
        if not opts:
            print('NOT SETTLED', X); continue
        best = min(opts, key=lambda z: z[1])
        out += [jobs[k] for k in best[0]]
    open(sys.argv[3], 'w').write('\n'.join(out) + '\n')
    print(f'wrote {len(out)} jobs to {sys.argv[3]}')
