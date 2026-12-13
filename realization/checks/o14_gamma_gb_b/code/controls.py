"""Positive and negative controls for the tests in gblib.py.

    python3 controls.py HALVESDIR

1. testB, positive: genuine type-B halves (12 stages, built as tableaux over F_q by
   ../../order14_lower_closed/halves.py; HALVESDIR holds halves.py and its output tmp/halves_<state>_<q>.json),
   put at the right end: U' = U_6(12) of the half; the left data are U_7 = annihilator of U' in V_7 and
   U = annihilator in V_6 of U' + tU' + JU' + <K>.  testB must find a fit at some root of Q.
   testA and testP are also run on them (no expectation; reported).
2. testA: planted planes U' = <J v, (t-w) v> over F_p (p = 1000039) must fit; random planes must not.
3. testP: planted planes U = <K/(t-Y), r> over F_{p^2} must fit; random planes must not."""
import sys, os, glob, json, random
from math import lcm
from gblib import Field, testA, quadratic_B, testB_at, testP_at, quotient_K, factor_degrees, KC

rnd = random.Random(20261213)


def ctl_B(hdir):
    sys.path.insert(0, hdir)
    import halves
    tally = {}
    for fn in sorted(glob.glob(os.path.join(hdir, 'tmp', 'halves_*.json'))):
        for st, q, par, c, x, z, A, C in json.load(open(fn)):
            Fh = halves.Fq(q)
            u6 = halves.U(Fh, A, C, 6, 12)          # entry j-1 belongs to t^j
            assert len(u6) == 2
            D = lcm(2, *[d for d, m in factor_degrees(q, KC[1:])])
            F = Field(q, D)
            Up = [[F.zero] + [F(a) for a in u] for u in u6]
            Up = [F.pad(u, 8) for u in Up]
            W = Up + [F.T(u) for u in Up] + [F.J(u) for u in Up] + [F.K()]
            if F.rank([F.pad(w, 8) for w in W]) != 5:
                key = (st, 'rank(U\'+tU\'+JU\'+K) != 5')
                tally[key] = tally.get(key, 0) + 1
                continue
            U7 = [[F.zero] + v for v in F.rightker(F.pairing_matrix([F.pad(u, 7) for u in Up], 7), 7)]
            U = [[F.zero] + v for v in F.rightker(F.pairing_matrix([F.pad(w, 8) for w in W], 6), 6)]
            assert len(U7) == 5 and len(U) == 2
            try:
                (Q0, Q1, Q2), rows, co = quadratic_B(F, U, U7)
                if Q0 == 0 and Q1 == 0 and Q2 == 0:
                    vb = ['EXAMINE Q = 0']
                else:
                    ys = [y for y, m in F.roots([Q0, Q1, Q2])]
                    vb = [testB_at(F, U, rows, y)[0] for y in ys] + (['y = infinity not tested'] if Q2 == 0 else [])
            except AssertionError as e:
                vb = ['error: %s' % e]
            okB = any(v is True for v in vb)
            va = testA(F, [F.pad(u, 7) for u in Up])[0]
            vp = any(testP_at(F, U, Y)[0] is True for Y, m in F.roots(KC[1:]))
            key = (st, 'testB fits' if okB else 'testB MISSES %s' % vb, 'testA %s' % va, 'testP %s' % vp)
            tally[key] = tally.get(key, 0) + 1
    for k_, v in sorted(tally.items(), key=str):
        print(v, k_)


def ctl_A(p=1000039):
    F = Field(p, 1)
    hit = neg = 0
    for i in range(50):
        v = [F.zero] + [F(rnd.randrange(p)) for _ in range(5)]       # v in V_5
        w = F(rnd.randrange(1, p))
        a = F.pad(F.J(v), 7)
        b = F.pad(F.lin((F.one, F.T(v)), (-w, v)), 7)
        s = [F(rnd.randrange(1, p)) for _ in range(4)]
        Up = [F.lin((s[0], a), (s[1], b)), F.lin((s[2], a), (s[3], b))]
        hit += testA(F, Up)[0] is True
        R = [[F.zero] + [F(rnd.randrange(p)) for _ in range(6)] for _ in range(2)]
        neg += testA(F, R)[0] is True
    print('testA: planted planes recognized %d of 50; random planes recognized %d of 50' % (hit, neg))


def ctl_P(p=1000039):
    D = lcm(2, *[d for d, m in factor_degrees(p, KC[1:])])
    F = Field(p, D)
    Ys = [Y for Y, m in F.roots(KC[1:])]
    hit = neg = 0
    for i in range(10):
        Y = Ys[i % len(Ys)]
        g = quotient_K(F, Y)
        r = [F.zero] + [F(rnd.randrange(p)) for _ in range(6)]
        s = [F(rnd.randrange(1, p)) for _ in range(4)]
        U = [F.lin((s[0], g), (s[1], r)), F.lin((s[2], g), (s[3], r))]
        hit += any(testP_at(F, U, Y2)[0] is True for Y2 in Ys)
        R = [[F.zero] + [F(rnd.randrange(p)) for _ in range(6)] for _ in range(2)]
        neg += any(testP_at(F, R, Y2)[0] is True for Y2 in Ys)
    print('testP: planted planes recognized %d of 10; random planes recognized %d of 10' % (hit, neg))


if __name__ == '__main__':
    ctl_A()
    ctl_P()
    ctl_B(sys.argv[1])
