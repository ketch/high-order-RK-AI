"""Checker B, round 6, task 4 (own code): count accepted fibres in the exact-verification outputs.

usage: python3 counts.py VERIFYDIR
Reads every STATE-LO-HI.out (STATE in Ib, IIa) and checks, per file: the name's range equals the summary line
"exact fibre range LO HI good N geometric zeros 54N"; N + (number of "skipped u/q" lines) = HI - LO; a
"seconds" line follows (the queue writes it only after the verifier exited with status 0); no other lines.
Per source: the ranges are disjoint and their union is [0, max HI) with no gap. Also re-enumerates the fibre
order of round5/exact.cpp (reduced fractions; for m = 1, 2, ... and v = 1..m with gcd 1 and m != v: m/v, -m/v,
v/m, -v/m) and checks that every skipped fraction lies at an index inside the range of the file that reports
it, and that no fraction repeats. Reports *.part files and verify/FAIL if present.
"""
import sys, re
from math import gcd
from pathlib import Path

root = Path(sys.argv[1])
need = {'Ib': 2823, 'IIa': 2755}
bound = {'Ib': 152424, 'IIa': 148752}

def enumerate_fibres(n):
    out = []; m = 0
    while len(out) < n:
        m += 1
        for v in range(1, m + 1):
            if gcd(m, v) != 1 or m == v:
                continue
            for (x, y) in ((m, v), (v, m)):
                for sgn in (1, -1):
                    out.append((sgn * x, y))
    return out[:n]

parts = sorted(root.glob('*.part'))
print('part files:', len(parts), [p.name for p in parts][:5])
print('FAIL file present:', (root / 'FAIL').exists())
ok = True
for st in ('Ib', 'IIa'):
    files = sorted(root.glob(f'{st}-*-*.out'), key=lambda p: int(p.name.split('-')[1]))
    ranges = []; good_total = 0; skipped_all = []
    for path in files:
        lo, hi = map(int, re.fullmatch(rf'{st}-(\d+)-(\d+)\.out', path.name).groups())
        lines = [l for l in path.read_text().splitlines() if l.strip()]
        skipped = [l for l in lines if l.startswith('skipped ')]
        summ = [l for l in lines if l.startswith('exact fibre range ')]
        secs = [l for l in lines if re.fullmatch(r'seconds \d+', l)]
        other = [l for l in lines if l not in skipped and l not in summ and l not in secs]
        assert len(summ) == 1 and len(secs) == 1 and not other, (path.name, other)
        assert lines[-1] == secs[0] and lines[-2] == summ[0], path.name
        m = re.fullmatch(r'exact fibre range (\d+) (\d+) good (\d+) geometric zeros (\d+)', summ[0])
        l2, h2, g, z = map(int, m.groups())
        assert (l2, h2) == (lo, hi) and z == 54 * g and g + len(skipped) == hi - lo, path.name
        for s in skipped:
            u, q = map(int, re.fullmatch(r'skipped (-?\d+)/(\d+)', s).groups())
            skipped_all.append((u, q, lo, hi))
        ranges.append((lo, hi)); good_total += g
    ranges.sort()
    contiguous = ranges[0][0] == 0 and all(ranges[i][1] == ranges[i + 1][0] for i in range(len(ranges) - 1))
    disjoint = all(ranges[i][1] <= ranges[i + 1][0] for i in range(len(ranges) - 1))
    top = ranges[-1][1]
    fib = enumerate_fibres(top)
    assert len(set(fib)) == len(fib), 'repeated fraction'
    assert all(gcd(abs(u), q) == 1 for u, q in fib)
    index = {fq: i for i, fq in enumerate(fib)}
    skipped_ok = all((u, q) in index and lo <= index[(u, q)] < hi for u, q, lo, hi in skipped_all)
    print(f'{st}: {len(files)} files, ranges disjoint {disjoint}, contiguous from 0 {contiguous}, indices 0..{top - 1}; '
          f'accepted fibres {good_total}, skipped {len(skipped_all)} '
          f'({", ".join(f"{u}/{q}" for u, q, _, _ in skipped_all)}); skipped fractions at their enumerated '
          f'indices: {skipped_ok}; 54 x accepted = {54 * good_total} vs residual bound {bound[st]}: '
          f'{"exceeds" if 54 * good_total > bound[st] else "DOES NOT exceed"} (need {need[st]})')
    ok &= disjoint and contiguous and skipped_ok and good_total >= need[st]
print('ALL CHECKS PASS' if ok and not parts else 'NOT COMPLETE / FAILED')
