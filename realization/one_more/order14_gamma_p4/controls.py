"""Controls for the tests of p4lib (testA, testB, testP).

  python3 controls.py HALVESDIR       HALVESDIR: a folder with halves.py of ../../checks/order14_lower_closed and
                                      its output tmp/halves_<state>_<q>.json (genuine type-B halves built as
                                      tableaux over F_q from all words of length <= 7)
1. testB, positive: every genuine type-B half H, put at the right (U' = U_6(12) of H), must be recognized:
   left U = (U'+tU'+JU')^perp, left U_7(12) = U'^perp, testB(U, U_7) contains True.  Same check as ctlB.py of
   ../order14_proof5, but with tableau-built halves and the code of p4lib.
2. testA, positive: 50 planted planes U' = <J v, (t-w) v> over Q (exact) are recognized; negative: 50 random planes over Q.
3. testP, positive: planes U = <K/(t-Y2), r> over Q(Y2) (Y2 a root of K/t, exact) are recognized; negative: random planes.
(No random negative control for testB: a random plane does not give a 2-dim U with U + tU + JU + <K> in U_7.)"""
import sys, os, glob, json, random
from fractions import Fraction
from exring import QQ, GF, Simple, Ext, rank, null
from p4lib import *

rnd = random.Random(7)


def ctl_B(hdir):
    sys.path.insert(0, hdir); import halves
    tot = {}; files = sorted(glob.glob(os.path.join(hdir, 'tmp', 'halves_*.json')))
    for fn in files:
        for st, q, par, c, x, z, A, C in json.load(open(fn)):
            F = halves.Fq(q); R = GF(q)
            u6 = halves.U(F, A, C, 6, 12); u7 = halves.U(F, A, C, 7, 12)
            Up = [[R.c(a) for a in u] for u in u6]; assert len(Up) == 2
            assert rank(R, [pad(R, [R.c(a) for a in v], 7) for v in u7] + [Kvec(R)]) == 5, 'K not in U_7(12) of the half'
            W = words(R, Up[0], Up[1])
            if rank(R, W) != 5: tot[(st, 'rank W != 5')] = tot.get((st, 'rank W != 5'), 0) + 1; continue
            U = perp(R, W, 7, 6); U7 = perp(R, Up, 6, 7)
            try: b = testB(R, U, U7)
            except Exception as e: b = 'error ' + type(e).__name__ + ' ' + str(e)[:60]
            a = testA(R, Up); p = testP(R, U)
            okB = isinstance(b, list) and any(v is True for v in b)
            key = (st, 'testB recognizes' if okB else 'testB MISSES: %s' % (b,), 'testA %s' % a, 'testP %s' % p)
            tot[key] = tot.get(key, 0) + 1
    for k_, v in sorted(tot.items(), key=str): print(v, k_)


def ctl_A():
    R = QQ(); hit = neg = 0
    for i in range(50):
        v = [R.c(rnd.randrange(-9, 10)) for _ in range(5)]; v[0] = R.c(rnd.randrange(1, 10))
        w = R.c(rnd.randrange(1, 10), rnd.randrange(1, 10)); a, b = pad(R, J(R, v), 6), shift(R, v, w)
        s = [R.c(rnd.randrange(1, 10)) for _ in range(4)]
        hit += testA(R, [lin(R, s[0], a, s[1], b), lin(R, s[2], a, s[3], b)]) is True
        r1 = [R.c(rnd.randrange(-9, 10)) for _ in range(6)]; r2 = [R.c(rnd.randrange(-9, 10)) for _ in range(6)]
        neg += testA(R, [r1, r2]) is True
    print('testA: planted planes recognized', hit, 'of 50; random planes recognized', neg, 'of 50')


def ctl_P():
    R0 = Simple(QQ(), [Fraction(x, 429) for x in KC], 'Y2'); Y2 = R0.gen; K = Kvec(R0)
    g = [R0.zero] * 7; g[6] = K[6]
    for i in range(6, 0, -1): g[i - 1] = R0.add(K[i - 1], R0.mul(Y2, g[i]))
    assert R0.iszero(g[0]); g = g[1:]
    hit = neg = 0
    for i in range(10):
        r = [R0.c(rnd.randrange(-9, 10)) for _ in range(6)]
        hit += testP(R0, [lin(R0, R0.one, g, R0.c(rnd.randrange(1, 9)), r), r]) is True
    R = QQ()
    for i in range(10):
        neg += testP(R, [[R.c(rnd.randrange(-9, 10)) for _ in range(6)] for _ in range(2)]) is True
    print('testP: planted planes over Q(Y2) recognized', hit, 'of 10; random planes over Q recognized', neg, 'of 10')


if __name__ == '__main__':
    ctl_A(); ctl_P(); ctl_B(sys.argv[1])
    print('done')
