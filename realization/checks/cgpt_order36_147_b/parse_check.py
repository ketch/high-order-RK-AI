"""Structure check of a tableau file (checker B, 2026-12-12), exact rational arithmetic on the decimal strings.
usage: python3 parse_check.py FILE S
Checks: line syntax, no duplicates, strictly lower triangular, row 1 empty, all b listed, every stage's increment used
(some a_{k,i} or b_i nonzero), with and without entries of absolute value below 1e-100; reports significant digits,
largest entries, tiny nonzero entries, listed zeros, unlisted strictly-lower entries, c = A1 range, sum b - 1."""
import sys
from fractions import Fraction as Fr

f, S = sys.argv[1], int(sys.argv[2])
a, b, head = {}, {}, []
digits = []
for line in open(f):
    w = line.split()
    if not w:
        continue
    if w[0].startswith('#'):
        head.append(line.rstrip()); continue
    if w[0] == 'a':
        assert len(w) == 4, line
        i, j = int(w[1]), int(w[2]); assert (i, j) not in a, ('duplicate', i, j)
        a[(i, j)] = (Fr(w[3]), w[3])
    elif w[0] == 'b':
        assert len(w) == 3, line
        i = int(w[1]); assert i not in b, ('duplicate b', i)
        b[i] = (Fr(w[2]), w[2])
    else:
        raise SystemExit('unknown line: ' + line)
    m = w[-1].lstrip('-').split('e')[0].replace('.', '').lstrip('0')
    if m: digits.append(len(m))
s = max(max(i for i, j in a), max(b))
print('header:'); [print('  ' + h) for h in head]
print('stages s =', s, '(expected %d):' % S, s == S)
bad = [(i, j) for (i, j) in a if not (1 <= j < i <= s)]
print('a entries listed', len(a), '; b entries listed', len(b), '; entries on/above diagonal or out of range:', len(bad))
assert s == S and not bad
print('row 1 entries:', sum(1 for (i, j) in a if i == 1), '; b indices listed 1..s:', sorted(b) == list(range(1, s + 1)))
print('strictly lower entries not listed (exact zeros):', s * (s - 1) // 2 - len(a))
print('listed zeros: a', sum(1 for v in a.values() if v[0] == 0), ', b', sum(1 for v in b.values() if v[0] == 0))
small = Fr(1, 10**100)
ta = [k for k, v in a.items() if v[0] != 0 and abs(v[0]) < small]
tb = [k for k, v in b.items() if v[0] != 0 and abs(v[0]) < small]
mx = lambda L: max(L) if L else 0
print('nonzero entries below 1e-100: a %d, b %d; largest %.2e' % (len(ta), len(tb), float(mx([abs(a[k][0]) for k in ta] + [abs(b[k][0]) for k in tb]))))
if ta: print('  examples:', ['a%s=%s' % (k, a[k][1][:22]) for k in sorted(ta)[:4]])
for lim, name in ((Fr(0), 'all nonzero entries'), (small, 'entries >= 1e-100 only')):
    used = set(j for (i, j), v in a.items() if abs(v[0]) > lim) | set(i for i, v in b.items() if abs(v[0]) > lim)
    print('stages never used (%s):' % name, sorted(set(range(1, s + 1)) - used))
print('significant digits of nonzero entries: min %d max %d' % (min(digits), max(digits)))
ia = max(a, key=lambda k: abs(a[k][0])); ib = max(b, key=lambda k: abs(b[k][0]))
print('max |a| = %.4e at %s; max |b| = %.4e at %d' % (float(abs(a[ia][0])), ia, float(abs(b[ib][0])), ib))
c = [sum((v[0] for (i, j), v in a.items() if i == k), Fr(0)) for k in range(1, s + 1)]
print('c = A1: min %.6f max %.6f; c_s - 1 = %.3e; sum b - 1 = %.3e' % (float(min(c)), float(max(c)), float(c[-1] - 1),
      float(sum(v[0] for v in b.values()) - 1)))
print('distinct c values (rounded to 1e-12):', len(set(round(float(x) * 1e12) for x in c)), '(float rounding, for orientation)')
