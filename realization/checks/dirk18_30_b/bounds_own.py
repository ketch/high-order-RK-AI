"""bounds_own.py (check B of dirk/order18_30/NOTES.md, Section A).

Own evaluator, written from the statements in dirk/lower/NOTES.md ([D]) and dirk/lower2/NOTES.md ([L2]);
it does not import the note's scripts or checks/dirk_lower2b/bounds2b.py.

Lower bounds on d_k = dim F_k at an end, by type (O: origin row, N: none):
  p <= 11 ([D], Lemma 4(e)):          O: d_k >= k-2 (k >= 2),   N: d_k >= k-1 (k >= 1)
  p >= 12 ([D], Lemma E):             O: d_3,d_4,d_5 >= 1,2,3; d_6 >= 5; d_7 >= 7; d_k >= 2k-7 (k >= 6), k <= p/2
          ([L2], Theorem 2):          N: d_5 >= 5; d_k >= 2k-5 (6 <= k <= p/2); d_k >= k-1 always
  growth ([D] Lemma 4(d), Lemma B(i)): d_(k+1) >= d_k+1 if d_k > 0; d_(k+1) >= d_k+2 for 7 <= k <= p-6 (O), 6 <= k (N)
  [L2] Theorem 1: d_(k+2) >= d_k+5 if K >= 15 (K = k in type O, k+1 in type N) and k+2 <= p/2
  FINDINGS 50 ([D] Thm 9 form): j+1 <= D^2+3D+1, D = d_(j+2)-d_j, when polynomials in E_(j+2) are unique.
All constraints are lower bounds d_(k+1) >= increasing function of earlier d's, so the pointwise minimum is
obtained greedily.

Counts ([D], table in the proof of Theorem 10; X = ends' types):
  p = 2q+1: OO: (q+1)+d_q+dh_q+1;  ON: (q+1)+d_q(O)+d_q(N);  NN: (q+1)+2 d_q(N)
  p = 2q:   OO: (q+1)+d_q+dh_(q-1);  ON: max((q+1)+d_q(O)+d_(q-1)(N), q+d_q(N)+d_(q-1)(O));  NN: q+d_q(N)+d_(q-1)(N)
"""
import sys

def mindims(typ, p):
    q = p // 2
    d = {0: 0}
    for k in range(1, q + 1):
        lo = 0
        if typ == 'O':
            lo = max(lo, k - 2)
            if p >= 12:
                lo = max(lo, {3: 1, 4: 2, 5: 3}.get(k, 0))
                if k >= 6: lo = max(lo, 2 * k - 7)
        else:
            lo = max(lo, k - 1)
            if p >= 12:
                if k == 5: lo = max(lo, 5)
                if k >= 6: lo = max(lo, 2 * k - 5)
        prev = d[k - 1]
        if prev > 0: lo = max(lo, prev + 1)
        j = k - 1
        if p >= 12 and ((typ == 'O' and 7 <= j <= p - 6) or (typ == 'N' and 6 <= j <= p - 6)):
            lo = max(lo, prev + 2)
        if k >= 2:
            kk = k - 2; K = kk if typ == 'O' else kk + 1
            if K >= 15: lo = max(lo, d[kk] + 5)
            # FINDINGS 50: need D with (k-2)+1 <= D^2+3D+1; only when polynomials in E_k are unique
            uniq = (2 * k <= p - 1) or (typ == 'O' and 2 * k <= p)
            if uniq and kk >= 0:
                D = 0
                while kk + 1 > D * D + 3 * D + 1: D += 1
                lo = max(lo, d[kk] + D)
        d[k] = lo
    return d

def counts(p):
    q = p // 2
    O = mindims('O', p); N = mindims('N', p)
    if p % 2:
        return {'OO': q + 1 + 2 * O[q] + 1, 'ON': q + 1 + O[q] + N[q], 'NN': q + 1 + 2 * N[q]}
    return {'OO': q + 1 + O[q] + O[q - 1],
            'ON': max(q + 1 + O[q] + N[q - 1], q + N[q] + O[q - 1]),
            'NN': q + N[q] + N[q - 1]}

if __name__ == '__main__':
    note_typeN = {12: 17, 13: 19, 14: 22, 15: 24, 16: 27, 17: 29, 18: 32, 19: 34, 20: 37, 21: 39, 22: 42}
    note_gen = {12: 15, 13: 18, 14: 20, 15: 23, 16: 25, 17: 28, 18: 30, 19: 33, 20: 35, 21: 38, 22: 40}
    best = {12: 15, 13: 18, 14: 20, 15: 23, 16: 26, 17: 29, 18: 32, 19: 36, 20: 39, 21: 43, 22: 47}   # README table [Q]
    print(' p |  OO  ON  NN | general=min | typeN=min(ON,NN) | note gen/typeN | best | typeN > best?')
    ok = True
    for p in range(6, 23):
        c = counts(p); g = min(c.values()); tn = min(c['ON'], c['NN'])
        ng = note_gen.get(p, ''); nt = note_typeN.get(p, '')
        flag = ''
        if p in note_gen and (g != ng or tn != nt): flag = '  MISMATCH'; ok = False
        print('%2d | %3d %3d %3d | %3d | %3d | %s/%s | %s | %s%s' % (p, c['OO'], c['ON'], c['NN'], g, tn, ng, nt,
              best.get(p, ''), (tn > best[p]) if p in best else '', flag))
    print('dims O at p=18:', mindims('O', 18)); print('dims N at p=18:', mindims('N', 18))
    print('all p=12..22 agree with the note:', ok)
