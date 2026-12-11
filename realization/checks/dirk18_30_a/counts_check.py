"""counts_check.py: independent recomputation of the stage counts of Section A of dirk/order18_30/NOTES.md.

Uses only the quoted lower bounds for the dimensions d_k = dim F_k at one end:
  type O: d_3 >= 1, d_4 >= 2, d_5 >= 3, d_k >= 2k-7 for k >= 6   (dirk/lower/NOTES.md, Lemma E; p >= 12)
  type N: d_5 >= 5, d_k >= 2k-5 for k >= 6                        (dirk/lower2/NOTES.md, Theorem 2; p >= 12)
and the table in the proof of Theorem 10 of dirk/lower/NOTES.md:
  p = 2q+1: OO = (q+1)+d_q+dh_q+1, ON = (q+1)+d_q(O)+dh_q(N), NN = (q+1)+d_q+dh_q
  p = 2q:   OO = (q+1)+d_q+dh_(q-1), ON = (q+1)+d_q(O)+dh_(q-1)(N), NN = q+d_q+dh_(q-1)
For ON at even p the other pairing q+d_q(N)+dh_(q-1)(O) is also valid; the maximum of both is taken.
For p < 12 (Theorem 10): d_k >= max(0, k-2) (O), d_k >= k-1 (N).
Compares with the log of dirk/order18_30/typeN_bounds.py (which imports checks/dirk_lower2b/bounds2b.py).
Run: python3 counts_check.py"""

def dO(k, p):
    if p >= 12:
        return {1: 0, 2: 0, 3: 1, 4: 2, 5: 3}.get(k, 2*k-7)
    return max(0, k-2)

def dN(k, p):
    if p >= 12:
        if k >= 6: return 2*k-5
        if k == 5: return 5
        return k-1            # Lemma 4(e) of [D]: d_k >= k-1 in type N
    return max(0, k-1)

def counts(p):
    q = p//2
    if p % 2:
        OO = (q+1)+2*dO(q, p)+1
        ON = (q+1)+dO(q, p)+dN(q, p)
        NN = (q+1)+2*dN(q, p)
    else:
        OO = (q+1)+dO(q, p)+dO(q-1, p)
        ON = max((q+1)+dO(q, p)+dN(q-1, p), q+dN(q, p)+dO(q-1, p))
        NN = q+dN(q, p)+dN(q-1, p)
    return OO, ON, NN

# best known methods: README (orders 12-22), Zhang via ../../dirk/LEADS.md for 6, 8, 10 (10: real 11-stage method)
known = {6: 5, 8: 8, 10: 11, 12: 15, 13: 18, 14: 20, 15: 23, 16: 26, 17: 29, 18: 32, 19: 36, 20: 39, 21: 43, 22: 47}
logged = {12: (15, 17, 18), 13: (18, 19, 21), 14: (20, 22, 23), 15: (23, 24, 26), 16: (25, 27, 28), 17: (28, 29, 31),
          18: (30, 32, 33), 19: (33, 34, 36), 20: (35, 37, 38), 21: (38, 39, 41), 22: (40, 42, 43)}
print(' p   OO  ON  NN  | min with N end | best known | N end > best known? | agrees with typeN_bounds.log')
for p in range(6, 23):
    OO, ON, NN = counts(p)
    nN = min(ON, NN)
    kn = known.get(p)
    flag = '-' if kn is None else ('yes' if nN > kn else 'no')
    ag = '-' if p not in logged else ('yes' if logged[p] == (OO, ON, NN) else 'NO')
    print('%2d  %3d %3d %3d  | %14d | %10s | %19s | %s' % (p, OO, ON, NN, nN, kn if kn else '-', flag, ag))
    if p in logged: assert logged[p] == (OO, ON, NN), p
# explicit statement of Proposition 1(a): with p = 18 and 30 stages, type N needs >= 32
assert min(counts(18)[1:]) == 32 and counts(18)[0] == 30
print('p = 18: OO = 30, an end of type N needs >= 32: confirmed')
