"""Checker B: the claim of NOTES.md Sections 1 and 3 that the dimensions forced
by 25 (28) stages do not by themselves contradict Corollaries 2-4.

A sign pattern of b (stage 1 at node 0, the others at distinct nodes in (0,1))
passes if for every k (2k+1 <= p) and every r <= d_k that can occur:
  Cor 3: d_k <= g_m (sign sequence on stages 2..s, F_k assumed nonzero on all
         of them, the worst case);
  Cor 4: for every nonnegative Q of degree <= m (all sign patterns, m <= 2;
         a sample for m >= 3): n+ >= k+1+r and n- >= r, with r the largest
         possible rank of F_k on S_Q, i.e. min(d_k, |S_Q minus stage 1|).
Patterns tested: 'fully alternating' and 'negatives isolated' with the counts
quoted in NOTES.md."""
from fractions import Fraction as Fr
from rklib import g_m, q_candidates, q_sign


def test(name, s, p, dk, signs):
    nodes = [Fr(0)] + [Fr(i, s) for i in range(1, s)]       # stage 1 at 0, others in (0,1)
    ok = True
    for k, d in dk.items():
        m = p - 1 - 2 * k
        cnt = [(1, 0) if sg > 0 else (0, 1) for sg in signs[1:]]
        gm = g_m(cnt, m)
        worst = None
        for qn, lead, roots in q_candidates(sorted(nodes), m):
            v = [sg * q_sign(lead, roots, x) for sg, x in zip(signs, nodes)]
            npos = sum(1 for x in v if x > 0); nneg = sum(1 for x in v if x < 0)
            r = min(d, sum(1 for x in v[1:] if x != 0))
            sl = min(npos - (k + 1 + r), nneg - r)
            if worst is None or sl < worst[0]:
                worst = (sl, qn, npos, nneg, r)
        good = d <= gm and worst[0] >= 0
        ok &= good
        print('  %s k=%d m=%d d_k=%d: g_m=%d (Cor3 %s); Cor4 worst slack %d at Q=%s (n+ %d, n- %d, r %d) -> %s' % (
            name, k, m, d, gm, 'ok' if d <= gm else 'FAILS', worst[0], worst[1], worst[2], worst[3], worst[4],
            'ok' if good else 'FAILS'))
    print('%s: %s\n' % (name, 'all inequalities hold' if ok else 'some inequality fails'))


def isolated(npos, nneg):
    # + - + - ... with the extra + at the end
    out = []
    for i in range(nneg):
        out += [1, -1]
    out += [1] * (npos - nneg)
    return out


d16 = {3: 1, 4: 2, 5: 3, 6: 5, 7: 7}
d17 = {3: 1, 4: 2, 5: 3, 6: 5, 7: 7, 8: 9}
# (16,25): stage 1 plus 24 stages
test('(16,25) fully alternating, b1>0', 25, 16, d16, [1] + [1, -1] * 12)
test('(16,25) 15+/9- isolated negatives, b1>0', 25, 16, d16, [1] + isolated(15, 9))
test('(16,25) 15+/9- isolated negatives, b1<0', 25, 16, d16, [-1] + isolated(15, 9))
# (17,28): stage 1 plus 27 stages
test('(17,28) fully alternating, b1>0', 28, 17, d17, [1] + [1, -1] * 13 + [1])
test('(17,28) 18+/9- isolated negatives, b1>0', 28, 17, d17, [1] + isolated(18, 9))
