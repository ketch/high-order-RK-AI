"""Read Zhang's record DIRK tableaux (orders 10-13) and recompute first row, c_1, a_11, c_s, a_ss, and the order
conditions (mod p for the finite-field witnesses, in floating point for the decimal CSV, exactly for rationals).

usage: python3 -I zhang_dirk_records.py ARCHIVE_RESEARCH_DIR
Reads data only (JSON/CSV); never executes archive code.
"""
import sys, os, json, csv
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rkcore import trees

R = sys.argv[1]
T, by = trees(14)


def modcheck(A, b, P, nmax):
    s = len(A)
    Phi, APhi = [], []
    bad = {}
    for k, (ch, n, g) in enumerate(T):
        if n > nmax + 1:
            break
        if not ch:
            v = [1] * s
        else:
            v = APhi[ch[0]][:]
            for c in ch[1:]:
                v = [(x * y) % P for x, y in zip(v, APhi[c])]
        Phi.append(v)
        APhi.append([sum(A[i][j] * v[j] for j in range(s)) % P for i in range(s)])
        res = (sum(b[i] * v[i] for i in range(s)) * g - 1) % P
        if res:
            bad[n] = bad.get(n, 0) + 1
    return bad


def floatcheck(A, b, nmax):
    s = len(A)
    Phi, APhi = [], []
    worst = {}
    for k, (ch, n, g) in enumerate(T):
        if n > nmax:
            break
        if not ch:
            v = [1.0] * s
        else:
            v = APhi[ch[0]][:]
            for c in ch[1:]:
                v = [x * y for x, y in zip(v, APhi[c])]
        Phi.append(v)
        APhi.append([sum(A[i][j] * v[j] for j in range(s)) for i in range(s)])
        d = abs(sum(b[i] * v[i] for i in range(s)) - 1.0 / g)
        worst[n] = max(worst.get(n, 0.0), d)
    return worst


def summary(name, A, b, c, zero):
    s = len(A)
    row1 = all(zero(x) for x in A[0])
    print('%s: s = %d, first row zero: %s, a_11 = %s, c_1 = %s, c_s = %s, a_ss = %s, b_s = %s' % (
        name, s, row1, A[0][0], c[0] if c else None, c[-1] if c else None, A[s - 1][s - 1], b[s - 1]))


# order 10, 11 stages, decimal CSV
f = os.path.join(R, 'causal-profile-reduction/dirk-order10-eleven-real-decimal.csv')
rows = list(csv.reader(open(f)))
hdr, rows = rows[0], rows[1:]
s = len(rows)
A = [[float(x) for x in r[3:3 + s]] for r in rows]
b = [float(r[2]) for r in rows]
c = [float(r[1]) for r in rows]
summary('order 10, ' + os.path.relpath(f, R), A, b, c, lambda x: x == 0)
print('   c_2 = %g, b_2 = %g, max |c - A1| = %.2e' % (c[1], b[1], max(abs(c[i] - sum(A[i])) for i in range(s))))
w = floatcheck(A, b, 11)
print('   max |b Phi - 1/gamma| by order (double precision, decimals stored to about 15 digits):',
      ' '.join('%d:%.1e' % (n, w[n]) for n in sorted(w)))

# finite-field witnesses
for rel, P_key, p in [('dirk11-thirteen-f331-k3/tableau.json', 'field', 11),
                      ('dirk12-fifteen-midpoint-prime-fields/witness-131-111-57-69.json', 'p', 12)]:
    d = json.load(open(os.path.join(R, rel)))
    P = int(d[P_key])
    A = [[int(x) % P for x in r] for r in d['A']]
    b = [int(x) % P for x in d['b']]
    c = [int(x) % P for x in d['c']]
    summary('order %d mod %d, %s' % (p, P, rel), A, b, c, lambda x: x == 0)
    print('   c = A1 mod P:', all(sum(A[i]) % P == c[i] for i in range(len(A))))
    bad = modcheck(A, b, P, p)
    ntrees = sum(len(by[n]) for n in range(1, p + 1))
    print('   trees of size <= %d (%d trees) failing mod %d: %d;  failing at size %d: %d of %d' % (
        p, ntrees, P, sum(v for n, v in bad.items() if n <= p), p + 1, bad.get(p + 1, 0), len(by[p + 1])))

# rational DIRK tableaux (exact)
for rel in ['dirk10-twelve-rational-three-ports/tableau.json', 'dirk12-seventeen-rational-boole/tableau17.json']:
    d = json.load(open(os.path.join(R, rel)))
    rows = d['A']
    s = len(rows)
    A = [[Fraction(x) for x in r] + [Fraction(0)] * (s - len(r)) for r in rows]
    b = [Fraction(x) for x in d['b']]
    c = [sum(r) for r in A]
    summary('order %s, %s' % (d.get('order'), rel), A, b, c, lambda x: x == 0)

# order 13 bank: rational functions [num coeffs, den coeffs] in r
rel = 'dirk13-two-free-copy-eight-bank/generic-eight.json'
d = json.load(open(os.path.join(R, rel)))
A = d['A']
row1 = all(not any(Fraction(z) for z in e[0]) for e in A[0])
def const(e):
    num = [Fraction(z) for z in e[0]] or [Fraction(0)]
    den = [Fraction(z) for z in e[1]]
    if len(num) == 1 and len(den) == 1:
        return num[0] / den[0]
    return None
print('order 13 old bank, %s: rows %d, first row zero: %s, a_21 = %s, a_22 = %s, c_2 = %s' % (
    rel, len(A), row1, const(A[1][0]), const(A[1][1]), const(A[1][0]) + const(A[1][1])))
