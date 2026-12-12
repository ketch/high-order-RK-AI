"""Own count of accepted exact fibres in the round-5 verification outputs (read-only).

Usage: python3 count_fibres.py VERIFY_DIR
Reads VERIFY_DIR/{Ib,IIa}-LO-HI.out (output of round5 exact.cpp via vqueue.sh).  Fails if a *.part file or a
FAIL file is present.  For each file it re-creates the fibre enumeration of exact.cpp (reduced fractions in the same
order), checks that the 'skipped' fractions are exactly fractions with index in [LO, HI), that the summary line
'exact fibre range LO HI good N geometric zeros 54N' matches the file name and N = HI - LO - #skipped, and that the
index ranges of different files are disjoint.  Counts the distinct accepted fractions per state and compares
54 * count with the residual pole bounds (9 p0 variant and 12,600 variant, Ib and IIa).
"""
import sys, re
from math import gcd
from pathlib import Path

def enumeration(n):
    """First n fractions (u, q) in the order of exact.cpp main()."""
    out = []
    m = 1
    while len(out) < n:
        for v in range(1, m + 1):
            if len(out) >= n: break
            if gcd(m, v) != 1: continue
            for (x, y) in ((m, v), (v, m)):
                if len(out) >= n: break
                if m == v: continue
                for sign in (1, -1):
                    if len(out) >= n: break
                    out.append((sign * x, y))
        m += 1
    return out

BOUNDS = {'Ib': {'9p0': 23814 + 54*2501 + 90*53, '12600': 12600 + 54*2501 + 90*53, 'round5': 208620},
          'IIa': {'9p0': 23814 + 54*2433 + 90*53, '12600': 12600 + 54*2433 + 90*53, 'round5': 204948}}

def main(vdir):
    vdir = Path(vdir)
    parts = sorted(vdir.glob('*.part'))
    if parts: raise SystemExit('partial outputs present: %d (%s ...)' % (len(parts), parts[0].name))
    if (vdir / 'FAIL').exists(): raise SystemExit('FAIL file present: ' + (vdir / 'FAIL').read_text())
    for st in ('Ib', 'IIa'):
        files = sorted(vdir.glob(st + '-*-*.out'), key=lambda p: int(p.name.split('-')[1]))
        hi_max = max(int(p.stem.split('-')[2]) for p in files)
        frac = enumeration(hi_max)
        used = set(); accepted = set(); skipped_all = []; seconds = 0
        for p in files:
            lo, hi = map(int, p.stem.split('-')[1:])
            idx = set(range(lo, hi))
            assert not (idx & used), 'overlap ' + p.name
            used |= idx
            lines = [l for l in p.read_text().splitlines() if l.strip()]
            sk = []; summary = None
            for l in lines:
                if l.startswith('skipped '):
                    u, q = map(int, l.split()[1].split('/')); sk.append((u, q))
                elif l.startswith('exact fibre range'):
                    assert summary is None, 'two summaries ' + p.name
                    summary = l
                elif l.startswith('seconds '):
                    seconds += int(l.split()[1])
                else:
                    raise AssertionError('unexpected line in %s: %r' % (p.name, l))
            m = re.fullmatch(r'exact fibre range (\d+) (\d+) good (\d+) geometric zeros (\d+)', summary or '')
            assert m, 'no summary ' + p.name
            a, b, n, z = map(int, m.groups())
            assert (a, b) == (lo, hi) and z == 54 * n and n == hi - lo - len(sk), 'counts ' + p.name
            here = [frac[i] for i in range(lo, hi)]
            assert len(set(here)) == len(here)
            assert set(sk) <= set(here) and len(set(sk)) == len(sk), 'skipped fraction outside range ' + p.name
            acc = set(here) - set(sk)
            assert not (acc & accepted)
            accepted |= acc; skipped_all += sk
        assert len(set(frac)) == len(frac)
        gaps = sorted(set(range(hi_max)) - used)
        n = len(accepted)
        print(f'{st}: {len(files)} range files, indices covered {len(used)} (max index {hi_max - 1}, '
              f'uncovered {len(gaps)}{": " + str(gaps[:10]) if gaps else ""}), accepted fibres {n}, '
              f'geometric zeros {54 * n}, skipped {len(skipped_all)}: '
              + ' '.join(f'{u}/{q}' for u, q in skipped_all))
        print(f'  sum of worker seconds {seconds} ({seconds / 3600:.1f} core-hours)')
        for name, bd in BOUNDS[st].items():
            need = bd // 54 + 1
            print(f'  bound {name}: residual poles <= {bd}, needs {need} fibres: '
                  + ('PASS' if 54 * n > bd else 'INSUFFICIENT') + f' (accepted minus needed: {n - need})')

if __name__ == '__main__':
    main(sys.argv[1])
