# Checker A, realization/parallel/p9: independent reader/evaluator of a complex tableau file
# (lines "a i j Re [Im]" and "b i Re [Im]"; missing entries are zero). Written from scratch (mpmath).
# Usage: python3 check_tab_a.py FILE [dps] [maxorder]
# Prints: strict lower triangularity, levels (longest dependency chain), widths, nodes, and the
# caterpillar defects b w 1 - <Q_w> for all words w in {A, C} of each length (exact rational <Q_w>).
import sys
from fractions import Fraction
import mpmath as mp

fn = sys.argv[1]
mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 300
maxord = int(sys.argv[3]) if len(sys.argv) > 3 else 10

A = {}; b = {}
for line in open(fn):
    t = line.split()
    if not t or t[0].startswith('#'):
        continue
    if t[0] == 'a':
        i, j = int(t[1]), int(t[2])
        assert (i, j) not in A, ('duplicate', i, j)
        A[(i, j)] = mp.mpc(mp.mpf(t[3]), mp.mpf(t[4]) if len(t) > 4 else 0)
    elif t[0] == 'b':
        i = int(t[1]); assert i not in b
        b[i] = mp.mpc(mp.mpf(t[2]), mp.mpf(t[3]) if len(t) > 3 else 0)
    else:
        raise ValueError('unexpected line: ' + line[:60])
s = max([i for (i, j) in A] + [j for (i, j) in A] + list(b))
print('stages', s, 'nonzero a entries', len(A), 'b entries', len(b))
# strict lower triangularity: every listed entry must have j < i, and be nonzero
upper = [(i, j) for (i, j) in A if j >= i]
print('entries with j >= i:', upper)
assert not upper
zero = [(i, j) for (i, j), v in A.items() if v == 0]
print('listed entries equal to zero:', zero)
# levels: longest chain of nonzero dependencies
lev = {}
for i in range(1, s + 1):
    deps = [lev[j] for (ii, j) in A if ii == i]
    lev[i] = 1 + max(deps) if deps else 0
print('levels', [lev[i] for i in range(1, s + 1)])
depth = 1 + max(lev.values())
widths = [sum(1 for i in lev if lev[i] == L) for L in range(depth)]
print('depth', depth, 'widths', widths)
same = [(i, j) for (i, j) in A if lev[i] == lev[j]]
assert not same
Am = mp.matrix(s, s)
for (i, j), v in A.items():
    Am[i - 1, j - 1] = v
bv = [b.get(i, mp.mpc(0)) for i in range(1, s + 1)]
c = [mp.fsum(Am[i, j] for j in range(s)) for i in range(s)]
print('nodes c = A 1:')
for i in range(s):
    print('  stage %2d level %d  c = %s' % (i + 1, lev[i + 1], mp.nstr(c[i], 12)))
print('max |Re a|, |Im a|:', mp.nstr(max(abs(v.real) for v in A.values()), 6), mp.nstr(max(abs(v.imag) for v in A.values()), 6))
print('max |Im b|, |Im c|:', mp.nstr(max(abs(x.imag) for x in bv), 6), mp.nstr(max(abs(x.imag) for x in c), 6))
print('sum b - 1 =', mp.nstr(abs(mp.fsum(bv) - 1), 5))

# polynomials as lists of Fractions (coefficient k = t^k)
def J(q):
    return [Fraction(0)] + [q[k] / (k + 1) for k in range(len(q))]
def T(q):
    return [Fraction(0)] + list(q)
def integ(q):
    return sum(q[k] / (k + 1) for k in range(len(q)))

# all words by prepending a letter: (word, vector w 1, Q_w)
level = [('', [mp.mpc(1)] * s, [Fraction(1)])]
maxdef = {}
nwords = 0
for L in range(0, maxord):
    absd = mp.mpf(0); reld = mp.mpf(0); worst = None
    for (w, v, q) in level:
        val = mp.fsum(bv[i] * v[i] for i in range(s))
        ex = integ(q)
        d = abs(val - mp.mpf(ex.numerator) / ex.denominator)
        r = d / abs(mp.mpf(ex.numerator) / ex.denominator)
        if r > reld:
            reld = r; worst = w
        absd = max(absd, d)
        nwords += 1
    print('|w| = %d (order %d condition): %4d words, max abs defect %s, max rel defect %s (word %s)'
          % (L, L + 1, len(level), mp.nstr(absd, 5), mp.nstr(reld, 5), worst))
    maxdef[L] = reld
    new = []
    for (w, v, q) in level:
        vA = [mp.fsum(Am[i, j] * v[j] for j in range(i)) for i in range(s)]
        vC = [c[i] * v[i] for i in range(s)]
        new.append(('A' + w, vA, J(q)))
        new.append(('C' + w, vC, T(q)))
    level = new
print('total words checked', nwords)
print('max rel defect over |w| <= %d: %s' % (maxord - 2, mp.nstr(max(maxdef[L] for L in range(maxord - 1)), 5)))
