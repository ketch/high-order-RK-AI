"""Check 0 for the second checker: the abstract Y-values (check1985b_common) equal (i) the concrete
case operators (all B-, D-cases, Bbar, Btil, Dbar) for every middle word of Table 2.1, and (ii) the
printed Y-column as transcribed by the first checker (check1985_cases.Ytab)."""
import sympy as sp
from check1985b_common import *
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    import check1985_cases as C1   # its module-level prints are suppressed

rows = ROWS()
Zs = []
for m, (l, Z, r) in rows.items():
    if Z not in Zs:
        Zs.append(Z)
ok, cnt, skip = verify_equivalences(Zs)
print(f'(i) concrete == abstract for all {cnt} (left kind, Z, right kind) triples in range: {ok} ({skip} triples skipped: a concrete word longer than 6)')
Y = Ytable()
# first checker's transcription in Butcher's u-notation; its symbols are distinct objects with the same names
s1 = {C1.P: P, C1.Q: Q, C1.R: R, C1.S: S, C1.Pb: Pb, C1.Qb: Qb, C1.Rb: Rb, C1.Sb: Sb,
      C1.c4: c4, C1.c5: c5, C1.c6: c6, C1.c7: c7}
Yp = C1.Ytab(C1.u, C1.R, C1.S)
allok = True
for m in sorted(Yp):
    d = sp.simplify(ex(Yp[m].subs(s1)) - Y[m])
    allok &= d == 0
    if d != 0:
        print('  row', m, 'differs:', fac(d))
print('(ii) abstract Y == printed Y (first checker transcription), rows', sorted(Yp), ':', allok)
# rows 20, 21 (u-tilde): printed Y20 = ut0 R + ut1 S, Y21 = (4ut0R+3ut1S) - c5(ut1R+ut2S)
ut = lambda j: Pt * C1.frx(7 - j) + Qt * C1.frx(6 - j)
y20 = ut(0) * R + ut(1) * S
y21 = (4 * ut(0) * R + 3 * ut(1) * S) - c5 * (ut(1) * R + ut(2) * S)
print('(ii) rows 20, 21 (u-tilde) match:', sp.simplify(ex(y20) - Y[20]) == 0, sp.simplify(ex(y21) - Y[21]) == 0)

# (iii) for each row, the concrete instances of its own kinds are all in range (word length <= 6)
lefts = {'B': [L for (L, _, _) in Bcases().values()], 'b': [ONE], 'Bbar': [Bbar_op()[0]], 'Btil': [Btil_op()[0]]}
rights = {'D': [d for (d, _, _) in Dcases().values()], 'c': [ONE], 'Dbar': [Dbar_op()[0]]}
mx = {}
for m, (l, Z, r) in rows.items():
    mx[m] = max(maxlen(mul(L, Z, Rr)) for L in lefts[l] for Rr in rights[r])
print('(iii) max concrete word length per row:', mx, ' all <= 6:', max(mx.values()) <= 6)
