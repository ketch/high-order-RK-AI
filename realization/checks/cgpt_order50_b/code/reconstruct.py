"""Step 1: try to recover exact rationals from the 410-digit decimals.

For each entry v of the decimal tableau, find the rational with the smallest
denominator in [v - tol, v + tol], tol = 1e-410 * max(1, |v|) (the README's
guarantee).  A reconstruction p/q is called credible only if q^2 * 2 tol < 1e-20,
i.e. the interval is far too short to contain a second rational of comparable
height.  Prints a histogram of log10(q) by row block and writes the credible
entries.

Usage: python3 reconstruct.py TABLEAU OUT.json
"""
import json
import sys
from fractions import Fraction
from math import log10


def parse(path):
    A, b = {}, {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        t = line.split()
        if t[0] == 'a':
            A[(int(t[1]), int(t[2]))] = t[3]
        else:
            b[int(t[1])] = t[2]
    return A, b


def dec(s):
    return Fraction(s)


def simplest(lo, hi):
    """Rational with smallest denominator in the closed interval [lo, hi], lo <= hi."""
    # standard continued-fraction algorithm
    from math import floor
    if lo <= 0 <= hi:
        return Fraction(0)
    if hi < 0:
        return -simplest(-hi, -lo)
    fl = lo.numerator // lo.denominator
    if Fraction(fl) == lo:
        return Fraction(fl)
    if fl + 1 <= hi:
        return Fraction(fl + 1)
    # lo, hi in (fl, fl+1)
    r = simplest(1 / (hi - fl), 1 / (lo - fl))
    return fl + 1 / r


def main():
    A, b = parse(sys.argv[1])
    out = {}
    stats = {}
    credible = 0
    total = 0
    worst = {}
    for key, s in list(A.items()) + [(('b', j), s) for j, s in b.items()]:
        v = dec(s)
        tol = Fraction(1, 10 ** 410) * max(1, abs(v))
        r = simplest(v - tol, v + tol)
        q = r.denominator
        lq = log10(q) if q > 1 else 0.0
        ok = q * q * 2 * tol < Fraction(1, 10 ** 20)
        total += 1
        row = key[0] if key[0] != 'b' else 267
        blk = 'rows 1-124' if row <= 124 else ('rows 125-138' if row <= 138 else ('rows 139-266' if row <= 266 else 'b'))
        st = stats.setdefault(blk, [0, 0, 0.0])
        st[0] += 1
        if ok:
            st[1] += 1
            credible += 1
            out[str(key)] = str(r)
        else:
            if row not in worst:
                worst[row] = (key, lq)
        st[2] = max(st[2], lq if ok else st[2])
    print('entries', total, 'credible', credible)
    for blk, (n, c, m) in sorted(stats.items()):
        print(f'{blk}: {n} entries, {c} credible, max log10 denominator among credible {m:.1f}')
    rows_bad = sorted(worst)
    print('first rows with a non-credible entry:', rows_bad[:20])
    for r in rows_bad[:5]:
        print('  row', r, 'first bad entry', worst[r][0], 'log10 q of simplest fit', round(worst[r][1], 1))
    # rows whose entries are all credible
    good_rows = [i for i in range(1, 268) if i not in worst]
    print('number of rows (of 266 + b) with all entries credible:', len(good_rows))
    print('largest prefix of fully credible rows: 1..', next(i for i in range(1, 268) if i in worst) - 1)
    json.dump(out, open(sys.argv[2], 'w'))


if __name__ == '__main__':
    main()
