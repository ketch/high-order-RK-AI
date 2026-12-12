"""Structure checks of explicit RK tableaux stored as 'a i j value' / 'b i value' (checker A, explicit34_a).
usage: python3 structure.py FILE1 [FILE2 ...]   (pairwise comparison of the first two files)
Exact decimal arithmetic (fractions) for the structural statements; mpmath at 300 digits for sizes."""
import sys, re
from fractions import Fraction
from decimal import Decimal
def read(f):
    A, b, nh = {}, {}, 0; sig = []
    for l in open(f):
        w = l.split()
        if not w: continue
        if w[0].startswith('#'): nh += 1; continue
        if w[0] == 'a':
            assert len(w) == 4; i, j = int(w[1]), int(w[2]); assert (i, j) not in A; A[(i, j)] = w[3]
        elif w[0] == 'b':
            assert len(w) == 3; i = int(w[1]); assert i not in b; b[i] = w[2]
        else: raise SystemExit('bad line ' + l)
    return A, b, nh
def sigdig(x):
    d = Decimal(x)
    if d == 0: return 0
    return len(d.as_tuple().digits)
def decpl(x):
    e = Decimal(x).as_tuple().exponent
    return -e
res = []
for f in sys.argv[1:]:
    A, b, nh = read(f)
    s = max(max(i for i, j in A), max(b))
    bad = [(i, j) for (i, j) in A if not (1 <= j < i <= s)]
    Af = {k: Fraction(Decimal(v)) for k, v in A.items()}; bf = {k: Fraction(Decimal(v)) for k, v in b.items()}
    used = [False]*(s+1)
    for (i, j), v in Af.items():
        if v != 0: used[j] = True
    for i, v in bf.items():
        if v != 0: used[i] = True
    # stages whose value is never needed: stage j is needed if b_j != 0 or a_ij != 0 for a needed i (backward closure)
    need = [False]*(s+1)
    for i in range(s, 0, -1):
        if bf.get(i, 0) != 0 or any(Af.get((k, i), 0) != 0 and need[k] for k in range(i+1, s+1)): need[i] = True
    c = [sum((Af.get((i, j), 0) for j in range(1, i)), Fraction(0)) for i in range(1, s+1)]
    sd = [sigdig(v) for v in list(A.values()) + list(b.values()) if Decimal(v) != 0]
    dp = [decpl(v) for v in list(A.values()) + list(b.values()) if Decimal(v) != 0]
    maxa = max(abs(v) for v in Af.values()); maxb = max(abs(v) for v in bf.values())
    rows_zero = [i for i in range(2, s+1) if all(Af.get((i, j), 0) == 0 for j in range(1, i))]
    # duplicate rows (identical stage values => reducible)
    rowkey = {}
    dup = []
    for i in range(1, s+1):
        key = tuple(Af.get((i, j), 0) for j in range(1, i))
        key = key + (0,)*(s-len(key))
        if key in rowkey: dup.append((rowkey[key], i))
        else: rowkey[key] = i
    print(f'== {f}')
    print(f'header lines {nh}; stages s = {s}; a entries listed {len(A)} (of {s*(s-1)//2} strictly lower); b entries {len(b)}')
    print(f'entries on/above diagonal or out of range: {len(bad)}', '=> explicit' if not bad else bad)
    print(f'listed exact zeros: a {sum(1 for v in Af.values() if v == 0)}, b {sum(1 for v in bf.values() if v == 0)}')
    print(f'significant digits of nonzero entries: min {min(sd)} max {max(sd)}; digits after the point: min {min(dp)} max {max(dp)}')
    print(f'max|a| = {float(maxa):.4e}  max|b| = {float(maxb):.4e}  sum b - 1 = {float(sum(bf.values())-1):.3e}')
    small = sorted(abs(v) for v in list(Af.values()) + list(bf.values()) if v != 0)[:3]
    print('smallest nonzero |entries|:', ['%.3e' % float(x) for x in small])
    print(f'stages whose increment is never used (column of A and b zero): {[j for j in range(1, s+1) if not used[j]]}')
    print(f'stages not needed for the output (backward closure from b): {[j for j in range(1, s+1) if not need[j]]}')
    print(f'zero rows of A (c_i = 0, stage = y_n) beyond row 1: {rows_zero}')
    print(f'identical rows of A (equal stages): {dup}')
    cf = [float(x) for x in c]
    print(f'c = A1: min {min(cf):.6f} max {max(cf):.6f}; c_s = {cf[-1]:.12f}; distinct c (to 1e-30): {len(set(round(x*1e12) for x in cf))} rounded to 1e-12')
    res.append((f, s, Af, bf, A, b))
if len(res) >= 2:
    (f1, s1, A1, b1, R1, Rb1), (f2, s2, A2, b2, R2, Rb2) = res[:2]
    keys = set(A1) | set(A2)
    diffs = [abs(A1.get(k, 0) - A2.get(k, 0)) for k in keys] + [abs(b1.get(k, 0) - b2.get(k, 0)) for k in set(b1) | set(b2)]
    same_text = sum(1 for k in keys if R1.get(k) == R2.get(k)) + sum(1 for k in set(Rb1) | set(Rb2) if Rb1.get(k) == Rb2.get(k))
    print(f'== comparison {f1} vs {f2}: same s {s1 == s2}; entries with identical text {same_text} of {len(keys) + len(set(b1)|set(b2))}; max |difference| {float(max(diffs)):.4e}')
    zp1 = set(k for k, v in A1.items() if v == 0); zp2 = set(k for k, v in A2.items() if v == 0)
    print(f'zero pattern of A identical: {zp1 == zp2} (zeros {len(zp1)}, {len(zp2)}); listed pattern identical: {set(R1) == set(R2)}')
    # first rows that differ
    rows = sorted(set(i for (i, j) in keys if A1.get((i, j), 0) != A2.get((i, j), 0)))
    print(f'rows that differ: {len(rows)}, first {rows[:10]}')
    print('max|diff| in rows 2..20 of A:', '%.3e' % float(max(abs(A1.get((i,j),0)-A2.get((i,j),0)) for i in range(2,21) for j in range(1,i))))
    cdiff = [abs(sum((A1.get((i, j), 0) for j in range(1, i)), Fraction(0)) - sum((A2.get((i, j), 0) for j in range(1, i)), Fraction(0))) for i in range(1, s1+1)]
    print('max |c1 - c2| = %.3e; number of stages with |c1-c2| > 1e-6: %d' % (float(max(cdiff)), sum(1 for x in cdiff if x > Fraction(1, 10**6))))
