"""wstar.py -- checker A: h1_next 3.2 / h1_t1 Section 5.  By h1_next Lemma B, a first block of 4 (b = 3) followed by a down
stage with U = W(4) != 0 forces Q_1(U) in JW, so U lies in W* = {w in W cap JW : t w in JW}.  For the b = 3, x >= 5 spaces
of h1_next's logs partial_b3_*.log we compute dim W* exactly over Q (own code).  W* = 0 means: no block of 4 in that space
can be followed by such a down stage, so the test could not have found one.  Chain spaces are rebuilt from 'desc'
(possible only without a random 'mix' row); pointmix and gapfam records carry their rows when written."""
import json, ast
from fractions import Fraction as Fr
from math import factorial
import mycl as L

def E(j, xi, k):   # (J^j w)(xi) for j >= 0, w^(-j)(xi) for j < 0, on V_k (t^1..t^k); written from the definition
    row = []
    for a in range(1, k + 1):
        if j >= 0:
            row.append(Fr(factorial(a), factorial(a + j)) * Fr(xi) ** (a + j))
        else:
            i = -j
            row.append(Fr(factorial(a), factorial(a - i)) * Fr(xi) ** (a - i) if a >= i else Fr(0))
    return row

def wstar_dim(rows):
    sp_ = L.Space(L.rows_to_polys(rows))
    N = sp_.N + 2
    W = [L.pad(w, N) for w in sp_.W]
    JW = [L.pad(L.Jp(w), N) for w in sp_.W]
    x = len(W)
    # unknown w = sum a_i W_i ; conditions w in JW and t w in JW: w = sum b_i JW_i, t w = sum c_i JW_i
    tW = [L.pad(L.tp(w), N) for w in sp_.W]
    cols = 3 * x
    rows_ = []
    for k in range(N):
        rows_.append([W[i][k] for i in range(x)] + [-JW[i][k] for i in range(x)] + [Fr(0)] * x)
        rows_.append([tW[i][k] for i in range(x)] + [Fr(0)] * x + [-JW[i][k] for i in range(x)])
    ker = L.nullspace(rows_, cols)
    return L.rank([v[:x] for v in ker], x) if ker else 0, sp_

def main():
  for fam in ['chain', 'pointmix', 'gapfam']:
      nb4 = 0; done = 0; zero = 0; skipped = 0; nz = []
      for line in open('../../h1_next/logs/partial_b3_%s.log' % fam):
          if not line.startswith('{'): continue
          d = json.loads(line)
          if d['b'] != 3 or d['x'] < 5: continue
          c4 = d['nblk'].count(4)
          if 'rows' in d:
              rows = [[Fr(a) for a in r] for r in d['rows']]
          elif fam == 'chain':
              desc = ast.literal_eval(d['desc'])
              if any(t[0] == 'mix' for t in desc):
                  skipped += c4; continue
              k = d['k']
              cons = [E(j, xi, k) for (xi, j0, Ln) in desc for j in range(j0, j0 + Ln + 1)]
              ker = L.nullspace(cons, k)
              rows = ker
          else:
              skipped += c4; continue
          dim, sp_ = wstar_dim(rows)
          if (sp_.x, sp_.b) != (d['x'], d['b']):
              print('MISMATCH rebuilding', d['desc'], (sp_.x, sp_.b), (d['x'], d['b'])); continue
          done += 1; nb4 += c4
          if dim == 0: zero += 1
          else: nz.append((d['desc'], dim, c4))
      print(fam, 'b=3,x>=5 spaces rebuilt', done, 'with W* = 0:', zero, 'blocks of 4 in rebuilt spaces', nb4,
            'blocks of 4 in spaces not rebuilt', skipped)
      for t in nz: print('   W* != 0:', t)

if __name__ == '__main__':
    main()
