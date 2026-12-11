"""Checker B: test of "structure H" on stored RKN methods, in exact rational arithmetic on the stored values
(decimal entries are read as the exact fractions they print). Own code.

Structure H, as stated in realization/rkn/order10/NOTES.md Section 4 (notation: A = abar, d = y' weights,
b = y weights, C = diag(c)):
  B    b_i = d_i (1 - c_i)                      all i
  S0   (A 1)_i = c_i^2 / 2                      all i      (and c_1 = 0)
  S1   (A c)_i = c_i^3 / 6, (A c^2)_i = c_i^4 / 12   i >= 3
  D    (d A)_j = d_j (1 - c_j)^2 / 2            all j
  Z2   d_2 = 0
  E    c_s = 1
For each item the largest absolute defect is printed. For decimal files the defects are compared with the number of
digits stored (an item "holds" if its defect is below 10^(3 - digits)); rational files give exact zeros.
Usage: python3 structH.py file1 [file2 ...] [--digits k]  (--digits caps the digit count used for the threshold)
"""
import sys
from fractions import Fraction
from rknlib import read


def digits_of(fn):
    """Median number of significant digits of the nonzero decimal entries (None if all entries are p/q)."""
    counts = []
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        v = line.split()[-1]
        if '/' in v or '.' not in v:
            continue  # rationals and integers are exact
        mant = v.lower().split('e')[0].replace('-', '').replace('+', '').replace('.', '').lstrip('0')
        if not mant:
            continue  # an exact zero
        nd = len(mant.rstrip('0')) if len(mant) > 60 else len(mant)
        counts.append(nd)
    return sorted(counts)[len(counts) // 2] if counts else None


def check(fn):
    A, c, d, b = read(fn)
    s = len(c)
    out = {}
    out['B  b-d(1-c)'] = max(abs(b[i] - d[i] * (1 - c[i])) for i in range(s))
    out['S0 A1-c^2/2'] = max(abs(sum(A[i]) - c[i] ** 2 / 2) for i in range(s))
    out['   c_1'] = abs(c[0])
    out['S1 Ac-c^3/6 (i>=3)'] = max(abs(sum(A[i][j] * c[j] for j in range(s)) - c[i] ** 3 / 6) for i in range(2, s))
    out['S1 Ac^2-c^4/12 (i>=3)'] = max(abs(sum(A[i][j] * c[j] ** 2 for j in range(s)) - c[i] ** 4 / 12)
                                       for i in range(2, s))
    out['   Ac-c^3/6 at i=2'] = abs(sum(A[1][j] * c[j] for j in range(s)) - c[1] ** 3 / 6)
    out['D  dA-d(1-c)^2/2'] = max(abs(sum(d[i] * A[i][j] for i in range(s)) - d[j] * (1 - c[j]) ** 2 / 2)
                                  for j in range(s))
    out['Z2 d_2'] = abs(d[1])
    out['E  c_s-1'] = abs(c[-1] - 1)
    # extra information
    out['   c_3-2c_2'] = abs(c[2] - 2 * c[1])
    out['   b_s'] = abs(b[-1])
    return out, c


if __name__ == '__main__':
    argv = sys.argv[1:]
    files = [a for k, a in enumerate(argv) if not a.startswith('--') and (k == 0 or argv[k - 1] != '--digits')]
    for fn in files:
        nd = digits_of(fn)
        if '--digits' in sys.argv:
            nd = min(nd, int(sys.argv[sys.argv.index('--digits') + 1]))
        tol = Fraction(1) if nd is None else Fraction(10) ** (3 - nd)
        out, c = check(fn)
        print(f'== {fn.split("/")[-1]}: s = {len(c)}, stored digits >= {nd if nd else "exact"}, threshold '
              f'{"0 (exact)" if nd is None else f"1e{3 - nd}"}')
        for kname, v in out.items():
            if nd is None:
                flag = 'holds (exact 0)' if v == 0 else 'FAILS'
            else:
                flag = 'holds' if v < tol else 'FAILS'
            if kname.startswith('   '):
                flag = ''
            print(f'  {kname:24s} {float(v):10.2e}  {flag}')
        print('  c =', ' '.join(f'{float(x):.6f}' for x in c))
