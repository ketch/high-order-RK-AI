"""Lower bounds of recount.py (Lemma G) against known upper bounds for S_RKN(p), p = 3..100.
Upper bounds used (all from the repository's notes, not rechecked here):
  RKN-specific, ../../rkn/NOTES.md Sections 1 and 5: S_RKN(p) <= 2, 3, 4, 5, 7, 8 at p = 3..8; S_RKN(9) <= 11
  (Filippi-Graf, [Q, N]); S_RKN(10) <= 11 (Hairer 1982, [Q, N]); S_RKN(12) <= 17 (Dormand-El-Mikkawy-Prince 1987b, [Q]).
  S_RKN(p) <= S_RK(p) (HNW (14.5)), S_RK from ../../../stage_bounds.md: p = 5..32 table (exact methods only:
  28 -> 89, 29 -> 94, 30 -> 100, 31 -> 116; at 32 only numerical methods, so the general formula is used),
  general p: (2/3) p^(3/2) + 4p.  Monotonicity: S_RKN(p) <= S_RKN(p') for p <= p'.
"""
import recount as R
rk = {5: 6, 6: 7, 7: 9, 8: 11, 9: 13, 10: 15, 11: 17, 12: 19, 13: 22, 14: 25, 15: 28, 16: 31, 17: 35, 18: 39, 19: 43,
      20: 47, 21: 52, 22: 56, 23: 60, 24: 65, 25: 71, 26: 76, 27: 83, 28: 89, 29: 94, 30: 100, 31: 116}
rkn = {3: 2, 4: 3, 5: 4, 6: 5, 7: 7, 8: 8, 9: 11, 10: 11, 12: 17}
P = 100
ub = {}
for p in range(3, P + 1):
    v = (2 * p ** 1.5) / 3 + 4 * p
    if p in rk: v = min(v, rk[p])
    if p in rkn: v = min(v, rkn[p])
    ub[p] = v
for p in range(P - 1, 2, -1):
    ub[p] = min(ub[p], ub[p + 1])
t = R.table(P, True, 2)
viol = [(p, t[p][0], ub[p]) for p in range(3, P + 1) if t[p][0] > ub[p]]
print('violations (p, lower, upper):', viol)
for p in (7, 8, 9, 10, 11, 12, 13, 20, 32, 50, 100):
    print(p, 'lower', t[p][0], 'upper', round(ub[p], 1))
print('smallest gap upper-lower over 3..100:', min((ub[p] - t[p][0], p) for p in range(3, P + 1)))
