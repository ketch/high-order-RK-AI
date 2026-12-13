"""Checker B control: genuine halves of type A (U_5(11) = <v0>) over F_q, built with the first checker's halves.py
(its functions, unchanged; its main program keeps only type B, this loop keeps the halves with dim U_5(11) = 1 and all
other dimensions right).  Put at the right end: testA on U_6(12) must fit; testB on the left data is reported.
python3 ctl_typeA.py HALVESDIR q1,q2,..."""
import sys, os, random, collections, cypari2
pari = cypari2.Pari(); pari.allocatemem(64 * 10**6, 4 * 10**9, silent=True)
here = os.path.dirname(os.path.abspath(__file__))
pari('setrand(11)'); pari('read("%s")' % os.path.join(here, 'p4b.gp'))
sys.path.insert(0, sys.argv[1]); import halves as H
cnt = collections.Counter()
for q in map(int, sys.argv[2].split(',')):
    F = H.Fq(q); rnd = random.Random(1)
    for st in ['Ia', 'Ib', 'IIa', 'IIb']:
        for r in H.enumerate_half(F, st):
            if r[0] == 'dimV': continue
            par, N9, N7, Q, x, z, p1, ph, V, c = r
            T = H.build(F, st, par, N9, N7, Q, p1, ph, x, z, c, rnd)
            if isinstance(T, str): continue
            A, C = T
            dims = [len(H.FE(F, A, C, k)[0]) for k in range(2, 8)]; pv = H.pivots(F, A, C, 7)
            u6 = H.U(F, A, C, 6, 12); u7 = H.U(F, A, C, 7, 12)
            if not (dims == [1, 2, 3, 5, 7, 9] and pv == list(range(2, 11)) and len(u6) == 2 and len(u7) == 5
                    and F.rank(u7 + [H.KC]) == 5 and len(H.U(F, A, C, 5, 9)) == 2 and len(H.U(F, A, C, 5, 11)) == 1):
                continue
            res = pari('ctlAone(%d, %s, %s)' % (q, u6, u7))
            cnt[(st, 'testA ' + str(res[0][0]), 'testB ' + str(res[1][0]))] += 1
for k in sorted(cnt): print('genuine type-A half:', k, cnt[k])
print('total', sum(cnt.values()))
