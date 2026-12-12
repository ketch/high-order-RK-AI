"""Comparisons of the exported tableaux (checker B of realization/certify29). [N], mpmath, 150 digits.
usage: python3 -B compare29.py REPO
 1. distance, relative to max(1, |a_ij|), between ../../../search/solutions/s94_p29_certify29_c29s.txt, ../../../search/solutions/s94_p29_certify29_c29.txt and the stored method erk29_94_a.txt (removed 2026-12-12; kept copy `search/solutions/s94_p29_certify29_c29s.txt`; see realization/cleanup/METHODS.md);
 2. first part: rows 1..47 of each tableau equal a * A of pred28_exact.json (a = the coordinate 'a' of the author box), and the
    nodes c_32 = a, c_43..c_47 = a * (mark ratios), c_1 = 0: the mark stages [0, 31, 42..46] (0-based) of Theorem E;
 (which opening is inside which tableau: opening_nodes.py)"""
import sys, json, mpmath
from mpmath import mpf
mpmath.mp.dps = 150; R = sys.argv[1]+'/realization'
def load(fn):
    A = {}; b = {}
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#') or t[0] not in 'ab': continue
        if t[0] == 'a': A[(int(t[1]), int(t[2]))] = mpf(t[3])
        else: b[int(t[1])] = mpf(t[2])
    s = max(b); return [[A.get((i+1, j+1), mpf(0)) for j in range(s)] for i in range(s)], [b.get(i+1, mpf(0)) for i in range(s)]
T = {k: load(f) for k, f in [('c29s', R+'/../search/solutions/s94_p29_certify29_c29s.txt'), ('c29', R+'/../search/solutions/s94_p29_certify29_c29.txt'), ('erk', R+'/../search/solutions/s94_p29_certify29_c29s.txt')]}
def dist(X, Y): return max([abs(p-q)/max(1, abs(q)) for r1, r2 in zip(X[0], Y[0]) for p, q in zip(r1, r2)]+[abs(p-q)/max(1, abs(q)) for p, q in zip(X[1], Y[1])])
for a_, b_ in [('c29s', 'erk'), ('c29', 'erk'), ('c29', 'c29s')]: print('distance %s - %s: %s' % (a_, b_, mpmath.nstr(dist(T[a_], T[b_]), 3)))
P = json.load(open(R+'/certify28/data/pred28_exact.json'))
for key, sub in [('c29s', 'out29s'), ('c29', 'out29')]:
    BX = json.load(open(R+'/certify29/data/%s/box.json' % sub)); nm = BX['names']; v = {n: mpf(m) for n, (m, r) in zip(nm, BX['box'])}
    A, b = T[key]; a = v['a']; d = v['d']
    PA = [[mpf(t[0]) for t in r] for r in P['A']]
    e1 = max(abs(A[i][j]-a*PA[i][j]) for i in range(47) for j in range(len(PA[i])))
    c = [mpmath.fsum(r) for r in A]; rat = [mpf(m) for m, r in P['ratios']]
    e2 = max([abs(c[0])]+[abs(c[31]-a)]+[abs(c[42+i]-a*rat[i]) for i in range(5)])
    print('%s: rows 1..47 = a * A(pred28_exact) to %s; |c_1|, |c_32 - a|, |c_(43+i) - a r_i|: max %s; a = %s, d = %s' % (key, mpmath.nstr(e1, 3), mpmath.nstr(e2, 3), mpmath.nstr(a, 12), mpmath.nstr(d, 12)))
    print('   nodes of the first part, stages 32, 43..47:', [mpmath.nstr(c[i], 8) for i in [31, 42, 43, 44, 45, 46]], '; b on stages 1..47 max %s' % mpmath.nstr(max(abs(t) for t in b[:47]), 3))
