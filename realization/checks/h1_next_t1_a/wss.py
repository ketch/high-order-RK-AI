"""wss.py -- checker A: stronger necessary condition from h1_next Lemma A (iii) and Lemma B for b = 3, n = 4 followed by a
down stage with U = W(4) != 0: D Q_1(U) = U + DU + EU lies in W and deg U = deg W.  So U lies in
W** = {u in W : u' in W, t u' in W}, and W** contains an element of degree deg W.  Computed exactly for the b = 3, x >= 5
spaces of h1_next's partial_b3_chain.log (rebuilt from desc when there is no random 'mix' row) and partial_b3_gapfam.log."""
import json, ast
from fractions import Fraction as Fr
import mycl as L
from wstar import E

def dpoly(p):
    return [Fr(j) * a for j, a in enumerate(p)][1:]

def wss(rows):
    sp_ = L.Space(L.rows_to_polys(rows))
    N = sp_.N + 1
    W = [L.pad(w, N) for w in sp_.W]; x = len(W)
    DW = [L.pad(dpoly(w), N) for w in sp_.W]
    EW = [L.pad(L.tp(dpoly(w)), N) for w in sp_.W]
    # unknowns a (u = sum a_i W_i), b (u' = sum b_i W_i), c (t u' = sum c_i W_i)
    rows_ = []
    for k in range(N):
        rows_.append([DW[i][k] for i in range(x)] + [-W[i][k] for i in range(x)] + [Fr(0)] * x)
        rows_.append([EW[i][k] for i in range(x)] + [Fr(0)] * x + [-W[i][k] for i in range(x)])
    ker = L.nullspace(rows_, 3 * x)
    A = L.span_basis([v[:x] for v in ker], x) if ker else []
    polys = [[sum(a[i] * W[i][k] for i in range(x)) for k in range(N)] for a in A]
    degW = max(max((k for k in range(N) if w[k] != 0)) for w in W)
    top = any(p[degW] != 0 for p in polys)
    return len(A), top, sp_

def main():
    for fam in ['chain', 'gapfam']:
        res = []
        for line in open('../../h1_next/logs/partial_b3_%s.log' % fam):
            if not line.startswith('{'): continue
            d = json.loads(line)
            if d['b'] != 3 or d['x'] < 5: continue
            if 'rows' in d:
                rows = [[Fr(a) for a in r] for r in d['rows']]
            else:
                desc = ast.literal_eval(d['desc'])
                if any(t[0] == 'mix' for t in desc): continue
                rows = L.nullspace([E(j, xi, d['k']) for (xi, j0, Ln) in desc for j in range(j0, j0 + Ln + 1)], d['k'])
            dim, top, sp_ = wss(rows)
            assert (sp_.x, sp_.b) == (d['x'], d['b'])
            res.append((d['desc'], d['nblk'].count(4), dim, top))
        print(fam, 'spaces', len(res), 'W** != 0:', sum(r[2] > 0 for r in res), 'W** has top degree:', sum(r[3] for r in res),
              '| spaces with a block of 4:', sum(r[1] > 0 for r in res), 'of them W** != 0:', sum(r[1] > 0 and r[2] > 0 for r in res),
              'with top degree:', sum(r[1] > 0 and r[3] for r in res))
        for r in res:
            if r[2] > 0: print('   ', r)

if __name__ == '__main__':
    main()
