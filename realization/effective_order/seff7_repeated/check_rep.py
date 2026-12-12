"""Independent 150-digit check of a stored method (layout a i j value / b i value / beta tree value; complex files
have two numbers, re im, per entry), using checker B's eob.py (trees, gamma, composition), not the Julia search code.
Prints: max gamma(t) |(alpha*beta)(t) - (beta*e)(t)| over |t| <= p with the stored beta, the nodes, the gap of the
repeated pair (i, j), the smallest gap among the other pairs, the row difference max_k |a_ik - a_jk| and the stage
B-series difference max_{|u| <= p-1} |(A Phi)_i(u) - (A Phi)_j(u)| (zero iff stages i and j can be merged without
changing alpha through order p), the D(1) defect and the classical order.
Usage: python3 check_rep.py file p i j"""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob
mp.mp.dps = 150
fn, p, ri, rj = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])


def num(w):
    return mp.mpc(w[0], w[1]) if len(w) == 2 else mp.mpf(w[0])


Ad, bd, betad = {}, {}, {}
for line in open(fn):
    if line.startswith('#') or not line.strip():
        continue
    w = line.split()
    if w[0] == 'a':
        Ad[(int(w[1]), int(w[2]))] = num(w[3:])
    elif w[0] == 'b':
        bd[int(w[1])] = num(w[2:])
    elif w[0] == 'beta':
        betad[eob.parse_tree(w[1])] = num(w[2:])
s = max(bd)
A = [[Ad.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
bb = [bd[i + 1] for i in range(s)]
trees = eob.trees_upto(p)
al, Phi, APhi = {}, {}, {}
for l in trees:
    for t in l:
        P = [mp.mpf(1)] * s
        for c in t:
            P = [P[i] * APhi[c][i] for i in range(s)]
        Phi[t] = P
        APhi[t] = [mp.fsum(A[i][j] * P[j] for j in range(s)) for i in range(s)]
        al[t] = mp.fsum(bb[i] * P[i] for i in range(s))
be = {t: betad.get(t, mp.mpf(0)) for l in trees for t in l}
be[()] = mp.mpf(0)
for t in trees[-1]:
    be[t] = mp.mpf(0)
ee = {t: mp.mpf(1) / eob.gamma(t) for l in trees for t in l}
alltrees = [t for l in trees for t in l]
r = max(abs(eob.gamma(t) * (eob.product_exact(al, be, t) - eob.product_exact(be, ee, t))) for t in alltrees)
c = [mp.fsum(row) for row in A]
i, j = ri - 1, rj - 1
rgap = abs(c[i] - c[j])
ogap = min(abs(c[k] - c[m]) for k in range(s) for m in range(k + 1, s) if (k, m) != (i, j))
rd = max(abs(A[i][k] - A[j][k]) for k in range(s))
sd = max(abs(APhi[t][i] - APhi[t][j]) for t in alltrees if eob.order(t) <= p - 1)
d1 = max(abs(mp.fsum(bb[k] * A[k][m] for k in range(s)) + bb[m] * (c[m] - 1)) for m in range(s))
cl = 0
for l in trees:
    if all(abs(al[t] - ee[t]) < mp.mpf(10) ** -40 for t in l):
        cl = eob.order(l[0])
    else:
        break
print(os.path.basename(fn), 's', s, 'p', p, 'residual %s' % mp.nstr(r, 3), '| c_%d - c_%d: %s' % (ri, rj, mp.nstr(rgap, 3)),
      'other gaps >= %s' % mp.nstr(ogap, 3), 'rd %s sd %s' % (mp.nstr(rd, 4), mp.nstr(sd, 4)), 'D(1) defect %s' % mp.nstr(d1, 3),
      'classical order %d' % cl, 'max|A,b| %s' % mp.nstr(max(max(abs(x) for x in row) for row in A + [bb]), 4))
print('  c =', [mp.nstr(x, 8) for x in c])
