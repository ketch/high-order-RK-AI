"""Coverage of the 41 systems of order8/NOTES.md Section 2 by msolve runs with result [1] (own logic, not status8.py).

Usage: python3 covc.py QUEUE_FILES... -- RESULTS
RESULTS is either a directory of msolve outputs NAME_PRIME.out (optionally DIR:PRIME) or a summary log of the author (lines
"NAME_PRIME rc=... [1] ..."); a run counts only if its output is the reduced basis [1].

For each system I list the cases that must all be empty, each case given by the set of flags other than node pairs and
the partition of the stages 1..7 into classes of equal nodes (from the pairs R<i>_<j>); a job matches a case if its
partition is the same and its flag set contains the case's required flags and otherwise only optional flags
(inequations that are justified in that system). Case lists (my reading of Section 2):
  N_i7:  base {bhat0,FF,ROWS,NZc1,NZ1-c7,NZd7,NZr0_i}, pairs {i,7}; rank cases (C4a|C4b) x (R4a|R4b); case (C4b,R4b)
         either as one job or split by the class of c_1:
           i >= 2: K1only;  c_1 = c_i = c_7;  c_1 = c_k with k in {2..6} minus {i}
           i  = 1: NU0z23456 + RH0z23456 (class of c_1 exactly {1,7});  c_1 = c_7 = c_k, k = 2..6
  S_i7:  {bhat0,START,c1=0,TF,ROWS} (optional NZc2,NZ1-c7,NZd7,NZr0_i), pairs {i,7}
  E_ij:  {bhat0,FF,END,c7=1,ROWSE<i>} (optional NZc1,NZd7,NZr1_i,NZr1_j), pairs {i,j}, 1 <= i < j <= 6
  SE_ij: {bhat0,START,c1=0,TF,END,c7=1,ROWSE<i>} (optional NZc2,NZd7,NZr1_i,NZr1_j), (i,j) != (1,2)
"""
import os
import re
import sys


def partition(pairs, n=7):
    parent = list(range(n + 1))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for i, j in pairs:
        a, b = find(i), find(j)
        parent[max(a, b)] = min(a, b)
    cls = {}
    for k in range(1, n + 1):
        cls.setdefault(find(k), set()).add(k)
    return frozenset(frozenset(c) for c in cls.values() if len(c) > 1)


def parse_flags(flags):
    pairs, other = [], set()
    for f in flags.split(','):
        m = re.fullmatch(r'R(\d)_(\d)', f)
        if m:
            pairs.append((int(m.group(1)), int(m.group(2))))
        elif f:
            other.add(f)
    return frozenset(other), partition(pairs)


def cases():
    out = {}
    for i in range(1, 7):
        base = {'bhat0', 'FF', 'ROWS', 'NZc1', 'NZ1-c7', 'NZd7', f'NZr0_{i}'}
        P = partition([(i, 7)])
        cs = []
        for cc, rr in (('C4a', 'R4a'), ('C4a', 'R4b'), ('C4b', 'R4a')):
            cs.append([(base | {cc, rr}, set(), P)])
        bb = base | {'C4b', 'R4b'}
        alts = [(bb, set(), P)]  # unsplit
        if i >= 2:
            split = [(bb | {'K1only'}, set(), P), (bb, set(), partition([(1, i), (1, 7)]))]
            split += [(bb, set(), partition([(i, 7), (1, k)])) for k in range(2, 7) if k != i]
        else:
            split = [(bb | {'NU0z23456', 'RH0z23456'}, set(), P)]
            split += [(bb, set(), partition([(1, 7), (1, k)])) for k in range(2, 7)]
        cs.append(('either', alts, split))
        out[f'N{i}7'] = cs
        out[f'S{i}7'] = [[({'bhat0', 'START', 'c1=0', 'TF', 'ROWS'}, {'NZc2', 'NZ1-c7', 'NZd7', f'NZr0_{i}'}, P)]]
    for i in range(1, 7):
        for j in range(i + 1, 7):
            P = partition([(i, j)])
            out[f'E{i}{j}'] = [[({'bhat0', 'FF', 'END', 'c7=1', f'ROWSE{i}'}, {'NZc1', 'NZd7', f'NZr1_{i}', f'NZr1_{j}'}, P)]]
            if (i, j) != (1, 2):
                out[f'SE{i}{j}'] = [[({'bhat0', 'START', 'c1=0', 'TF', 'END', 'c7=1', f'ROWSE{i}'},
                                      {'NZc2', 'NZd7', f'NZr1_{i}', f'NZr1_{j}'}, P)]]
    return out


def matches(job, case):
    other, part = job
    req, opt, P = case
    return part == P and req <= other and other <= (req | opt)


def main():
    k = sys.argv.index('--')
    qfiles, res = sys.argv[1:k], sys.argv[k + 1]
    jobs = {}
    for fn in qfiles:
        for line in open(fn):
            x = line.split()
            if len(x) == 5 and x[3] == 'lin' and x[1:3] == ['8', '7']:
                jobs[x[0]] = parse_flags(x[4])
    one = set()
    prime = None
    if ':' in res:  # DIR:PRIME selects the outputs modulo one prime
        res, prime = res.split(':')
    if os.path.isdir(res):
        for f in os.listdir(res):
            m = re.fullmatch(r'(.+)_(\d+)\.out', f)
            if m and prime is not None and m.group(2) != prime:
                continue
            if m:
                txt = open(os.path.join(res, f)).read()
                if re.search(r'#length of basis:\s+1 element', txt) and txt.rstrip().endswith('[1]:'):
                    one.add(m.group(1))
    else:
        for line in open(res):
            m = re.match(r'(\S+)_\d+ rc=0 .*\[1\]', line)
            if m:
                one.add(m.group(1))
    good = {n: jobs[n] for n in one if n in jobs}
    unknown = sorted(one - set(jobs))
    nsettled = 0
    for sysname, cs in cases().items():
        detail, ok = [], True
        for c in cs:
            if isinstance(c, tuple) and c[0] == 'either':
                _, alts, split = c
                a = [n for n in good if any(matches(good[n], x) for x in alts)]
                s = [[n for n in good if matches(good[n], x)] for x in split]
                if a:
                    detail.append('bb:' + a[0])
                elif all(s):
                    detail.append('bb split:' + '+'.join(x[0] for x in s))
                else:
                    ok = False
                    detail.append(f'bb MISSING ({sum(1 for x in s if not x)} of {len(s)} split cases open)')
            else:
                a = [n for n in good if any(matches(good[n], x) for x in c)]
                if a:
                    detail.append(a[0])
                else:
                    ok = False
                    detail.append('MISSING')
        nsettled += ok
        print(f'{sysname:6s} {"settled" if ok else "OPEN   "} ' + ', '.join(detail))
    used = len(good)
    print(f'{nsettled} of {len(cases())} systems settled; {used} runs with [1] matched to queue entries; '
          f'[1] runs not in the queue files: {unknown}')


if __name__ == '__main__':
    main()
