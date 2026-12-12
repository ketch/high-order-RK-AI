"""Check B (2026-12-12): compare each new 150-digit export with the archived numerical tableau it claims to be near.
usage: python3 compare_archive.py   (run from the repository root)
For each pair: same set of listed positions, same stage count, same zero pattern (exact zeros in either file), strictly
lower triangular A, and max over positions of |new - old| / max(1, |old|) (the README's normalization), computed in exact
decimal arithmetic. Also prints a_21 of each new file, the number of printed digits, and sum(b) - 1 for both files."""
import sys
from decimal import Decimal, getcontext
getcontext().prec = 500

PAIRS = [
    ('search/solutions/s122_p33_exactA33t_1.txt', 'realization/explicit33/methods/erk33_122_A33t_1d.txt', 122, '1e-83'),
    ('search/solutions/s122_p33_exactA33t_2.txt', 'realization/explicit33/methods/erk33_122_A33t_2d.txt', 122, '1e-83'),
    ('search/solutions/s122_p33_exactA33u_1.txt', 'realization/explicit33/methods/erk33_122_A33u_1d.txt', 122, '1e-84'),
    ('search/solutions/s131_p34_exactB34a_1.txt', 'realization/explicit34/methods/erk34_131_B34a_1d.txt', 131, '1e-65'),
    ('search/solutions/s131_p34_exactB34a_59.txt', 'realization/explicit34/methods/erk34_131_B34a_59d.txt', 131, '1e-65'),
]


def read(f):
    ent, order, digits = {}, [], []
    for line in open(f):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            assert len(w) == 4, line
            k = ('a', int(w[1]), int(w[2])); v = w[3]
        elif w[0] == 'b':
            assert len(w) == 3, line
            k = ('b', int(w[1])); v = w[2]
        else:
            raise ValueError('unknown line ' + line)
        assert k not in ent, 'duplicate ' + str(k)
        ent[k] = Decimal(v); order.append(k)
        m = v.lstrip('-').split('e')[0].split('E')[0].replace('.', '').lstrip('0')
        digits.append(len(m))
    return ent, order, digits


a21 = []
for new, old, s, claim in PAIRS:
    En, On, Dn = read(new); Eo, Oo, Do = read(old)
    print('==', new.split('/')[-1], 'vs', old.split('/')[-1])
    for name, E in (('new', En), ('old', Eo)):
        st = max(max(k[1] for k in E), max(k[2] for k in E if k[0] == 'a'))
        bad = [k for k in E if k[0] == 'a' and not (1 <= k[2] < k[1] <= s)]
        print('  %s: stages %d, entries %d, a on/above diagonal or out of range: %d, b listed %d'
              % (name, st, len(E), len(bad), sum(1 for k in E if k[0] == 'b')))
        assert st == s and not bad
    print('  same listed positions:', set(En) == set(Eo), '; same line order:', On == Oo)
    zn = {k for k, v in En.items() if v == 0}; zo = {k for k, v in Eo.items() if v == 0}
    print('  exact zeros: new %d, old %d, same set: %s' % (len(zn), len(zo), zn == zo))
    common = set(En) & set(Eo)
    worst, wk = Decimal(0), None
    for k in common:
        d = abs(En[k] - Eo[k]) / max(Decimal(1), abs(Eo[k]))
        if d > worst:
            worst, wk = d, k
    for k in set(En) ^ set(Eo):  # positions listed in only one file count as zero in the other
        v = En.get(k, Eo.get(k)); d = abs(v)
        if d > worst:
            worst, wk = d, k
    print('  max |new-old|/max(1,|old|) = %.3e at %s  (README claims < %s: %s)'
          % (worst, wk, claim, worst < Decimal(claim)))
    # support (listed and nonzero) of each file; unlisted entries are zero
    sn = {k for k, v in En.items() if v != 0}; so = {k for k, v in Eo.items() if v != 0}
    print('  nonzero entries: new %d, old %d; listed in old only: %d, in new only: %d'
          % (len(sn), len(so), len(set(Eo) - set(En)), len(set(En) - set(Eo))))
    on = so - sn; no = sn - so
    print('  nonzero in old, zero in new: %d%s' % (len(on), ('; max |old| there %.2e' % max(abs(Eo[k]) for k in on)) if on else ''))
    print('  nonzero in new, zero or unlisted in old: %d%s' % (len(no), ('; max |new| there %.2e' % max(abs(En[k]) for k in no)) if no else ''))
    big = lambda S, E: {k for k in S if abs(E[k]) >= Decimal('1e-40')}
    print('  entries with |x| >= 1e-40: new %d, old %d, same positions: %s'
          % (len(big(sn, En)), len(big(so, Eo)), big(sn, En) == big(so, Eo)))
    sgn = sum(1 for k in big(sn, En) & big(so, Eo) if (En[k] > 0) != (Eo[k] > 0))
    print('  sign disagreements among those: %d' % sgn)
    # order of stages: nodes c_i = sum_j a_ij in both files
    cn = [sum(v for k, v in En.items() if k[0] == 'a' and k[1] == i) for i in range(1, s + 1)]
    co = [sum(v for k, v in Eo.items() if k[0] == 'a' and k[1] == i) for i in range(1, s + 1)]
    print('  max |c_new - c_old| = %.3e; c_s new = %.6f' % (max(abs(x - y) for x, y in zip(cn, co)), cn[-1]))
    # how small are entries of the new file that are zero in the old file, and vice versa
    tiny_new = [abs(v) for k, v in En.items() if v != 0 and abs(v) < Decimal('1e-60')]
    print('  new nonzero entries below 1e-60: %d%s' % (len(tiny_new), ('; largest %.2e' % max(tiny_new)) if tiny_new else ''))
    print('  significant digits printed: new min %d max %d; old min %d max %d'
          % (min(d for d, k in zip(Dn, On) if En[k] != 0), max(Dn), min(d for d, k in zip(Do, Oo) if Eo[k] != 0), max(Do)))
    sbn = sum(v for k, v in En.items() if k[0] == 'b') - 1; sbo = sum(v for k, v in Eo.items() if k[0] == 'b') - 1
    print('  sum(b) - 1 on the decimals: new %.3e, old %.3e' % (sbn, sbo))
    a21.append((new.split('/')[-1], En[('a', 2, 1)], Eo[('a', 2, 1)]))
print('== a_21 (new, archived)')
for n, x, y in a21:
    print('  %-32s %.12f  %.12f' % (n, x, y))
vals = [x for _, x, _ in a21]
print('  pairwise min |difference| of new a_21:', '%.3e' % min(abs(vals[i] - vals[j]) for i in range(5) for j in range(i)))
