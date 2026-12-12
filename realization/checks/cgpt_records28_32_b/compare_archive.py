"""Check B of cgpt/certify-records-28-32 (2026-12-12): compare each new 150-digit export with the archived numerical
tableau it claims to be near. usage: python3 compare_archive.py   (run from the repository root)
For each pair: stage count, strict lower triangularity, listed positions, exact-zero pattern, support above thresholds,
signs, node order, and max over positions of |new - old| / max(1, |old|) (the README's normalization; a position listed
in only one file counts as zero in the other), in exact decimal arithmetic. Also a_21, sum(b) - 1, digits printed,
tiny entries, unused stages, and the distance between the two order-32 exports (also up to sorting the stages by node)."""
from decimal import Decimal, getcontext
getcontext().prec = 500

T = 'cgpt/certify-records-28-32/tableaux/'
PAIRS = [
    ('b28w_1', T + 's88_p28_exactb28w_1.txt', 'realization/moderate/explicit13/methods/erk28_88_a.txt', 88, '1e-67', '1e-131'),
    ('j31P_94', T + 's107_p31_exactj31P_94.txt', 'realization/moderate/explicit13/methods/erk31_107_a.txt', 107, '1e-66', '1e-88'),
    ('Z32s_120', T + 's115_p32_exactZ32s_120.txt', 'realization/diag32/methods/erk32_115_Z32s_120d.txt', 115, '1e-58', '1e-88'),
    ('Z32s_231', T + 's115_p32_exactZ32s_231.txt', 'realization/diag32/methods/erk32_115_Z32s_231d.txt', 115, '1e-45', '1e-88'),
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


def nodes(E, s):
    c = [Decimal(0)] * (s + 1)
    for k, v in E.items():
        if k[0] == 'a':
            c[k[1]] += v
    return c[1:]


def used(E, s, thr):
    u = [False] * (s + 1)
    for k, v in E.items():
        if abs(v) > thr:
            u[k[2] if k[0] == 'a' else k[1]] = True
    return [i for i in range(1, s + 1) if not u[i]]


keep = {}
for name, new, old, s, claim, mid in PAIRS:
    En, On, Dn = read(new); Eo, Oo, Do = read(old)
    keep[name] = En
    print('==', name, ':', new.split('/')[-1], 'vs', old.split('/')[-1])
    for lab, E in (('new', En), ('old', Eo)):
        st = max(max(k[1] for k in E), max(k[2] for k in E if k[0] == 'a'))
        bad = [k for k in E if k[0] == 'a' and not (1 <= k[2] < k[1] <= s)]
        row1 = [k for k in E if k[0] == 'a' and k[1] == 1]
        print('  %s: stages %d, entries listed %d (a %d, b %d), a on/above diagonal or out of range: %d, row-1 entries %d'
              % (lab, st, len(E), sum(1 for k in E if k[0] == 'a'), sum(1 for k in E if k[0] == 'b'), len(bad), len(row1)))
        assert st == s and not bad
    full = {('a', i, j) for i in range(1, s + 1) for j in range(1, i)} | {('b', i) for i in range(1, s + 1)}
    print('  new lists every strictly lower a_ij and every b_i: %s' % (set(En) == full))
    print('  same listed positions: %s; old positions missing from new: %d' % (set(En) == set(Eo), len(set(Eo) - set(En))))
    worst, wk = Decimal(0), None
    for k in set(En) | set(Eo):
        x = En.get(k, Decimal(0)); y = Eo.get(k, Decimal(0))
        d = abs(x - y) / max(Decimal(1), abs(y))
        if d > worst:
            worst, wk = d, k
    print('  max |new-old|/max(1,|old|) = %.3e at %s  (README claims < %s: %s)' % (worst, wk, claim, worst < Decimal(claim)))
    sn = {k for k, v in En.items() if v != 0}; so = {k for k, v in Eo.items() if v != 0}
    print('  nonzero entries: new %d, old %d' % (len(sn), len(so)))
    on = so - sn; no = sn - so
    print('  nonzero in old, zero/unlisted in new: %d%s' % (len(on), ('; max |old| there %.2e' % max(abs(Eo[k]) for k in on)) if on else ''))
    print('  nonzero in new, zero/unlisted in old: %d%s' % (len(no), ('; max |new| there %.2e' % max(abs(En[k]) for k in no)) if no else ''))
    for thr in ('1e-40', '1e-20'):
        T_ = Decimal(thr)
        bn = {k for k in sn if abs(En[k]) >= T_}; bo = {k for k in so if abs(Eo[k]) >= T_}
        sgn = sum(1 for k in bn & bo if (En[k] > 0) != (Eo[k] > 0))
        print('  entries with |x| >= %s: new %d, old %d, same positions: %s, sign disagreements %d'
              % (thr, len(bn), len(bo), bn == bo, sgn))
    cn = nodes(En, s); co = nodes(Eo, s)
    print('  max |c_new - c_old| = %.3e; c_s new = %.6f; c_1..3 new = %s' % (max(abs(x - y) for x, y in zip(cn, co)), cn[-1],
          ', '.join('%.9f' % x for x in cn[:3])))
    srt = sorted(range(s), key=lambda i: cn[i])
    print('  nodes nondecreasing in stage order: %s; distinct nodes (to 1e-30): %d' %
          (all(cn[i] <= cn[i + 1] for i in range(s - 1)), len({round(float(x), 12) for x in cn})))
    tiny = sorted(abs(v) for k, v in En.items() if v != 0 and abs(v) < Decimal('1e-100'))
    tinyb = [k[1] for k, v in En.items() if k[0] == 'b' and v != 0 and abs(v) < Decimal('1e-100')]
    tinya = [k for k, v in En.items() if k[0] == 'a' and v != 0 and abs(v) < Decimal('1e-100')]
    print('  new nonzero entries below 1e-100: a %d, b %d%s' % (len(tinya), len(tinyb), ('; largest %.2e' % tiny[-1]) if tiny else ''))
    if tinyb:
        print('    b indices:', sorted(tinyb))
    print('  stages unused (all a_ki, b_i zero): new %s, old %s; new with entries <= 1e-100 set to zero: %s'
          % (used(En, s, 0), used(Eo, s, 0), used(En, s, Decimal('1e-100'))))
    print('  digits printed (nonzero entries): new min %d max %d; old min %d max %d'
          % (min(d for d, k in zip(Dn, On) if En[k] != 0), max(Dn), min(d for d, k in zip(Do, Oo) if Eo[k] != 0), max(Do)))
    print('  max |a| new %.3e, max |b| new %.3e' % (max(abs(v) for k, v in En.items() if k[0] == 'a'),
                                                   max(abs(v) for k, v in En.items() if k[0] == 'b')))
    sbn = sum(v for k, v in En.items() if k[0] == 'b') - 1; sbo = sum(v for k, v in Eo.items() if k[0] == 'b') - 1
    print('  sum(b) - 1 on the decimals: new %.3e, old %.3e' % (sbn, sbo))
    print('  a_21: new %.15f old %.15f' % (En[('a', 2, 1)], Eo.get(('a', 2, 1), Decimal(0))))

print('== the two order-32 exports')
E1, E2 = keep['Z32s_120'], keep['Z32s_231']
s = 115
d = max(abs(E1.get(k, 0) - E2.get(k, 0)) for k in set(E1) | set(E2))
print('  max entrywise |difference| (same stage numbering): %.3e' % d)
c1 = nodes(E1, s); c2 = nodes(E2, s)
print('  sorted nodes: max |difference| %.3e' % max(abs(x - y) for x, y in zip(sorted(c1), sorted(c2))))
b1 = sorted(v for k, v in E1.items() if k[0] == 'b'); b2 = sorted(v for k, v in E2.items() if k[0] == 'b')
print('  sorted weights: max |difference| %.3e' % max(abs(x - y) for x, y in zip(b1, b2)))
for lab, E in (('120', E1), ('231', E2)):
    print('  %s: a_21 = %.12f, sum of |b_i| = %.6e' % (lab, E[('a', 2, 1)], sum(abs(v) for k, v in E.items() if k[0] == 'b')))
