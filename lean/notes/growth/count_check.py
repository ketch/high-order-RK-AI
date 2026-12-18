"""count_check.py: which closed-form stage bounds follow from which growth facts, in the form of the count of
RKShort/Higher.lean (thm:higher). Used for the table in blueprint.md, Section 2. Laptop, under 1 s.

Count (as in Higher.lean): p = 2q: n >= (q+1+d_q) + dhat_(q-1);
p = 2q+1: n >= (q+1+d_q) + min(1 + dhat_q [end column, start dhat_5 >= s_eig], dhat_q [no end column, start dhat_5 >= s_noeig]).
d_5 >= 5 and d_(k+1) >= d_k+2 for 5 <= k <= p-5 (lem:two) always. Optional facts:
  g10: d_(k+2) >= d_k+5 for k >= 9, 2(k+1)+1 <= p        (growth10 Theorem 1 with checks/growth10 2.2; any Sit)
  k8:  d_10 >= d_8+5 for p >= 18                          (growth12 Theorem 2; any Sit)
  d9:  d_9 >= 14 for p >= 18                              (growth9b Theorem 1)
  d10: d_10 >= 17 for p >= 20                             (growth12 Theorem 1)
The same facts are used for the rows (hat side); s_eig = 6 needs the order12 lemma (h != 0 => dim hat-F_5 >= 6),
s_noeig = 7 needs lem:two at k = 4 in situation (iii) (checks/order16_end/CHECK.md, Section 6).
Controls: with no fact the output is 5q-11 / 5q-8 (Lean now); 'd9' with (6, 7) gives FINDINGS 153 (35, 39, 41, 44, 46);
'd9 g10' gives FINDINGS 160 (47, 51, 53, ... at 22..); all four give FINDINGS 163 (42, 46, 48, 51, ... at 20..).
"""
import functools


def least(p, start, K, facts):
    """least possible d_K given d_5 >= start and the facts"""
    @functools.lru_cache(None)
    def go(k, d2, d1):                      # d2 = d_(k-2), d1 = d_(k-1); choose d_k
        if k > K:
            return d1
        lo = d1 + 2
        if 'd9' in facts and k == 9 and p >= 18: lo = max(lo, 14)
        if 'd10' in facts and k == 10 and p >= 20: lo = max(lo, 17)
        if 'g10' in facts and d2 is not None and k - 2 >= 9 and 2 * (k - 1) + 1 <= p: lo = max(lo, d2 + 5)
        if 'k8' in facts and k == 10 and p >= 18: lo = max(lo, d2 + 5)
        return min(go(k + 1, d1, d) for d in range(lo, lo + 4))
    return start if K == 5 else go(6, None, start)


def bound(p, facts, s_eig=5, s_noeig=6):
    q = p // 2
    if p % 2 == 0:
        return q + 1 + least(p, 5, q, facts) + least(p, 5, q - 1, facts)
    return q + 1 + least(p, 5, q, facts) + min(1 + least(p, s_eig, q, facts), least(p, s_noeig, q, facts))


if __name__ == '__main__':
    cases = [('Lean now', set(), 5, 6), ('g10', {'g10'}, 5, 6), ('g10 k8', {'g10', 'k8'}, 5, 6),
             ('d9 left end only', None, 5, 6), ('d9 (FINDINGS 153)', {'d9'}, 6, 7),
             ('d9 g10 (FINDINGS 160)', {'d9', 'g10'}, 6, 7), ('all (FINDINGS 163)', {'d9', 'g10', 'k8', 'd10'}, 6, 7)]
    print('p:', list(range(18, 33)), 40, 60, 100)
    for name, f, se, sn in cases:
        if f is None:   # d9 at the left end only: columns with d9, rows without
            row = [(p // 2 + 1 + least(p, 5, p // 2, {'d9'}) + (least(p, 5, p // 2 - 1, set()) if p % 2 == 0 else
                    min(1 + least(p, 5, p // 2, set()), least(p, 6, p // 2, set())))) for p in list(range(18, 33)) + [40, 60, 100]]
        else:
            row = [bound(p, f, se, sn) for p in list(range(18, 33)) + [40, 60, 100]]
        print(name, row)
    # closed forms, checked for 18 <= p <= 100
    for p in range(18, 101):
        q = p // 2
        old = 5 * q - 11 if p % 2 == 0 else 5 * q - 8
        f1 = 6 * q - 21 if p % 2 == 0 else 6 * q - 18 + q % 2
        f2 = 6 * q - 20 if p % 2 == 0 else 6 * q - 16 - q % 2
        assert bound(p, {'g10'}) == max(old, f1), p
        assert bound(p, {'g10', 'k8'}) == max(old, f2), p
    assert [bound(p, set()) for p in range(18, 101)] == [5 * (p // 2) - (11 if p % 2 == 0 else 8) for p in range(18, 101)]
    assert [bound(p, {'d9'}, 6, 7) for p in range(18, 23)] == [35, 39, 41, 44, 46]
    assert [bound(p, {'d9', 'g10'}, 6, 7) for p in range(22, 32)] == [47, 51, 53, 56, 59, 63, 65, 68, 71, 75]
    assert [bound(p, {'d9', 'g10', 'k8', 'd10'}, 6, 7) for p in range(20, 31)] == [42, 46, 48, 51, 54, 58, 60, 63, 66, 70, 72]
    print('closed forms: g10: 6q-21 (p=2q>=20), 6q-18+(q mod 2) (p=2q+1>=19); g10 k8: 6q-20, 6q-16-(q mod 2); controls pass')
