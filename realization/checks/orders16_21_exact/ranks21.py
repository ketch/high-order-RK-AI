"""Logs every linear system solved by join21.py (in a scratch copy): conditions x rows, number of pivots, against the exact rank known from the proof (CHECK.md). usage: ranks21.py COPY"""
import sys, os
sys.path.insert(0, os.path.abspath(sys.argv[1])+'/cgpt/priority-work'); import join21 as j
old, log = j.lin, []
def lin(M, t): log.append((len(M), len(M[0]), len(j.pivots(M)))); return old(M, t)
j.lin = lin; j.build(return_blocks=True)
# expected (conditions, available rows or coefficients, exact rank): 16' g, mult; 17'; 18' (one more condition); 19'; 20'; rho_0; chain 1..6; ten coefficient rows
D = lambda deg, m: (m, deg, m)
ex = [D(8, 5), (8, 7, 6), (8, 7, 6), D(9, 8), (9, 6, 5), (9, 6, 5), D(9, 7), (9, 7, 6), (10, 7, 6), D(9, 6), (9, 8, 7), (9, 8, 7), D(9, 5), (9, 9, 8), (9, 9, 8), (10, 6, 6)]+[(10, 6+i, min(10, 6+i)) for i in range(6)]+[(10, 12, 10)]*10
print('systems:', len(log), 'expected:', len(ex)); [print('  ', a, b, 'ok' if a == b else 'DIFFERENT') for a, b in zip(log, ex)]; print('all ranks as expected:', log == ex)
