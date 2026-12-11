"""g_test.py: test of Conjecture G (NOTES.md, Section 4) on 12-stage ends in general position (dumps of open_k with the
orders 2 3 4 5 5 6 6 7 7 8 8).  For each end: all pairs (a_13, c_13) for a stage of order >= 9 [with K9 if KO], keep those
whose words span and with U_9(13) = 8, U_8(13) = 5 (faithful); then the same for stage 14 (U_9 = 7, U_8 = 4).
Free parameters of a solution space are sampled twice.  Exact modulo P.   python3 g_test.py DUMP NMAX USEK"""
import sys
import modtools as M, addstage as S
fn, nmax, useK = sys.argv[1], int(sys.argv[2]), sys.argv[3] == '1'
tot = [0, 0, 0, 0]
for P, A, c in M.read_dumps(fn)[:nmax]:
    T = M.Tab(P, A, c); tot[0] += 1; got13 = got14 = 0
    for (a, cc, fd) in S.pairs(T, 9, useK):
        for rnd in (1, 2):
            T2, r = S.build(T, 9, a, cc, useK, rnd)
            if S.wordrank(T2) != T2.n: continue
            F2 = T2.F(9)
            if len(T2.U(9, 13, F2)[0]) != 8 or len(T2.U(8, 13, F2)[0]) != 5: continue
            got13 += 1
            for (a2, c2, fd2) in S.pairs(T2, 9, useK, F2):
                for rnd2 in (1, 2):
                    T3, r3 = S.build(T2, 9, a2, c2, useK, rnd2)
                    if S.wordrank(T3) != T3.n: continue
                    F3 = T3.F(9)
                    if len(T3.U(9, 14, F3)[0]) == 7 and len(T3.U(8, 14, F3)[0]) == 4:
                        got14 += 1; print('  stage 14 found: end', tot[0], (a, cc), (a2, c2), flush=True); break
            break
    tot[1] += got13 > 0; tot[2] += got13; tot[3] += got14 > 0
    print('end %d: faithful genuine stage-13 extensions %d, ends with a stage 14: %d' % (tot[0], got13, got14), flush=True)
print('P=%d K9=%s: ends %d, with a stage 13: %d (extensions %d), with stages 13 and 14: %d' % (P, useK, tot[0], tot[1], tot[2], tot[3]))
