"""Check A of realization/rkn/order8/NOTES.md: exhaustiveness of the case splits as actually run.

For each of the 41 systems I list the cases of my own derivation (CHECK.md Section 3) with the constraints that are
valid for every method in that case; a msolve run settles a case if it returned [1] and every constraint (flag) it
imposed is valid in the case (node equalities compared as partitions, so c_j := c_i and c_i := c_1, c_j := c_1 are
recognized).  Flags as documented in gen8.py (checked against its code by reading, CHECK.md Section 4).
Reads the summary logs and queue files of ../../rkn/order8/.  Usage: python3 coverage.py"""
import re
import itertools

D = '../../rkn/order8/'
PRIMES = ['65521', '1073741789']


def load_runs(prime):
    runs = {}
    for line in open(D + f'summary_{prime}.log'):
        m = re.match(r'(\S+)_' + prime + r' rc=(\S+) time=(\S+)s?', line)
        if not m:
            continue
        name = m.group(1)
        empty = m.group(2) == '0' and '#length of basis: 1 element ' in line and '[1]' in line
        fm = re.search(r'flags (\S+)\s*$', line)
        flags = fm.group(1).split(',') if fm else None
        mm = re.search(r'characteristic (\d+)', line)
        if mm:
            assert mm.group(1) == prime, line
        r = runs.setdefault(name, {'empty': False, 'flags': flags, 'nonempty_basis': False})
        r['empty'] = r['empty'] or empty
        if m.group(2) == '0' and not empty:
            r['nonempty_basis'] = True
        if flags:
            if r['flags'] and r['flags'] != flags:
                raise SystemExit(f'flags changed between runs of {name}')
            r['flags'] = flags
    # problem size from queue files
    modes = {}
    import glob
    for fn in glob.glob(D + 'queue_*.txt'):
        for line in open(fn):
            t = line.split()
            if len(t) >= 4:
                modes.setdefault(t[0], set()).add(tuple(t[1:4]))
    # runs whose summary line lacks the flags: take them from the queue files (must be unique), and say so
    qflags = {}
    for fn in glob.glob(D + 'queue_*.txt'):
        for line in open(fn):
            t = line.split()
            if len(t) >= 5:
                qflags.setdefault(t[0], set()).add(t[4])
    for name, r in runs.items():
        if name in qflags and len(qflags[name]) != 1:
            raise SystemExit(f'{name}: different flags in different queue files')
        if r['flags'] is None and name in qflags:
            r['flags'] = next(iter(qflags[name])).split(',')
            print(f'  note: summary line of {name} (prime {prime}) has no flags; taken from the queue files: {r["flags"]}')
        elif r['flags'] is not None and name in qflags and r['flags'] != next(iter(qflags[name])).split(','):
            raise SystemExit(f'{name}: flags in the summary differ from the queue files')
    return runs, modes


class Partition:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)

    def same(self, a, b):
        return self.find(a) == self.find(b)


def split_flags(flags):
    eqs, other = [], set()
    for f in flags:
        if re.fullmatch(r'R\d_\d', f):
            i, j = f[1:].split('_')
            eqs.append((f'c{i}', f'c{j}'))
        elif re.fullmatch(r'c\d=\d', f):
            k, v = f.split('=')
            eqs.append((k, 'const' + v))
        else:
            other.add(f)
    return eqs, other


def implied(run_flags, case_eqs, case_valid):
    """every constraint of the run holds in the case"""
    eqs, other = split_flags(run_flags)
    P = Partition()
    for a, b in case_eqs:
        P.union(a, b)
    if P.same('const0', 'const1'):
        raise SystemExit('bad case')
    for a, b in eqs:
        if not P.same(a, b):
            return False
    for f in other:
        if f in case_valid:
            continue
        m = re.fullmatch(r'(NU0z|RH0z)(\d+)', f)
        if m and all(f'{m.group(1)}{ch}' in case_valid for ch in m.group(2)):
            continue
        return False
    return True


def cases():
    """dict: system -> list of (case name, equalities, valid flags)"""
    out = {}
    split4 = [('aa', 'C4a', 'R4a'), ('ab', 'C4a', 'R4b'), ('ba', 'C4b', 'R4a'), ('bb', 'C4b', 'R4b')]
    for i in range(1, 7):
        base = {'bhat0', 'FF', 'ROWS', 'NZc1', 'NZ1-c7', 'NZd7', f'NZr0_{i}'}
        eq = [(f'c{i}', 'c7')]
        cs = []
        for nm, cc, rr in split4:
            v = base | {cc, rr}
            if nm != 'bb':
                cs.append((nm, eq, v))
                continue
            # class of c_1 (my derivation): i >= 2: {1} alone | contains i or 7 | contains k in {2..6}\{i};
            # i = 1: {1,7} exactly | contains k in {2..6}
            if i >= 2:
                cs.append(('bb/K1', eq, v | {'K1only'} | {f'NU0z{k}' for k in range(2, 8)} | {'RH0z1'}))
                cs.append(('bb/c1=ci=c7', eq + [('c1', f'c{i}')], v))
                for k in range(2, 7):
                    if k != i:
                        cs.append((f'bb/c1=c{k}', eq + [('c1', f'c{k}')], v))
            else:
                cs.append(('bb/K17', eq, v | {f'NU0z{k}' for k in range(2, 7)} | {f'RH0z{k}' for k in range(2, 7)}))
                for k in range(2, 7):
                    cs.append((f'bb/c1=c{k}', eq + [('c1', f'c{k}')], v))
        out[f'N{i}7'] = [('whole', eq, base)] + cs
        baseS = {'bhat0', 'START', 'TF', 'ROWS', 'NZc2', 'NZ1-c7', 'NZd7', f'NZr0_{i}'}
        eqS = [('c1', 'const0'), (f'c{i}', 'c7')]
        out[f'S{i}7'] = [('whole', eqS, baseS)]
    for i, j in itertools.combinations(range(1, 7), 2):
        baseE = {'bhat0', 'FF', 'END', f'ROWSE{i}', f'ROWSE{j}', 'NZc1', 'NZd7', f'NZr1_{i}', f'NZr1_{j}'}
        out[f'E{i}{j}'] = [('whole', [('c7', 'const1'), (f'c{i}', f'c{j}')], baseE)]
        if (i, j) != (1, 2):
            baseSE = {'bhat0', 'START', 'TF', 'END', f'ROWSE{i}', f'ROWSE{j}', 'NZc2', 'NZd7', f'NZr1_{i}', f'NZr1_{j}'}
            out[f'SE{i}{j}'] = [('whole', [('c1', 'const0'), ('c7', 'const1'), (f'c{i}', f'c{j}')], baseSE)]
    return out


def main():
    allc = cases()
    assert len(allc) == 41
    for prime in PRIMES:
        runs, modes = load_runs(prime)
        print(f'=== prime {prime}: {len(runs)} runs in the summary log')
        nonempty = [k for k, r in runs.items() if r['nonempty_basis'] and not k.startswith('ctrl')]
        print(f'  runs (not controls) that finished with a basis other than [1]: {nonempty}')
        settled = 0
        for X, cs in allc.items():
            whole = cs[0]
            okruns = lambda case: sorted(k for k, r in runs.items()
                                         if r['empty'] and r['flags'] and not k.startswith('ctrl')
                                         and all(md[0:2] == ('8', '7') and md[2] in ('lin', 'full') for md in modes.get(k, {('8', '7', 'lin')}))
                                         and implied(r['flags'], case[1], case[2]))
            w = okruns(whole)
            if w:
                print(f'  {X:5s} settled by {w}')
                settled += 1
                continue
            # split cases: aa, ab, ba, and bb or its subcases
            sub = cs[1:]
            if not sub:
                print(f'  {X:5s} NOT SETTLED')
                continue
            res = {}
            for nm, eq, v in sub:
                res[nm] = okruns((nm, eq, v))
            bbsub = {k: v for k, v in res.items() if k.startswith('bb/')}
            parts_ok = all(res[k] for k in ('aa', 'ab', 'ba')) and (res.get('bb') or all(bbsub.values()))
            # 'bb' as a whole case
            bbwhole = okruns(('bb', whole[1], whole[2] | {'C4b', 'R4b'}))
            parts_ok = all(res[k] for k in ('aa', 'ab', 'ba')) and (bool(bbwhole) or all(bbsub.values()))
            print(f'  {X:5s} {"settled" if parts_ok else "NOT SETTLED"} by cases: '
                  + '; '.join(f'{k}: {res[k][:2]}' for k in ('aa', 'ab', 'ba'))
                  + (f'; bb: {bbwhole}' if bbwhole else '; bb split: ' + '; '.join(f'{k[3:]}: {v[:1]}' for k, v in bbsub.items())))
            settled += parts_ok
        print(f'  {settled} of 41 systems settled modulo {prime}')


if __name__ == '__main__':
    main()
