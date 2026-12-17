# Order 15 with 27 stages: the mod-31 pair in characteristic 0

Date: 2026-12-18. One AI agent. Not checked by anyone else, not peer reviewed, not formalized.
Continues `../order15_27/NOTES.md` ([O]), `../order15_27b/NOTES.md` ([O2]), `../order15_27c/NOTES.md` ([O3]).

**Status: order 15 with 27 stages is still undecided. Lower bound 27, best method 28. No bound changes.**

Labels: [P] proved here by hand (short, unchecked); [X] exact computation; [M] modulo a prime (exact over F_p, not a
statement in characteristic 0); [H] hypothesis or heuristic; [Q] quoted. Notation as in [O], Section 1: v0 spans
T_5(11) (type A), o = J v0, primes for the reflected (right) end, B(f,g) = int_0^1 f(t) g(1-t) dt, U = T_6(12),
L = T_7(12), W = T_7(15). A *self pair* is a pair with v0' proportional to v0 (same scale).

## 0. Results

The premise of the brief needs a correction first: the pairs that [O] found modulo 37, 41 and 83 contain ends that are
not realizable ([O3], Section 3), so there is no exceptional resultant to find for them. What remains is the pair
modulo 31, of which [O3] built 32 tableaux over F_31 that do not lift to Z/31^2. This work explains that pair.

1. [P] **The six equations of [O], Section 6 (case a = 0) are necessary under a stated hypothesis** (Section 1):
   if o lies in T_6(13) and o' in T'_6(13) ("(H)"), then o' is B-orthogonal to Jo, tJo, J^2 o, and
   a_k = B(t^k o, o') = x_14 y_14 c_14^k. So a = 0 if and only if o is in T_6(14) or o' in T'_6(14).
   [M] All 32 tableaux of [O3] satisfy (H) at both ends, have o in T_6(14), a = 0, and v0' proportional to v0
   (`check_six.py`, `logs/check_six.log`).
2. [X] **Self pairs with a = 0 and (H): v0 is one of 16 conjugate points** of P^4 (Section 2). The eliminant P16 is
   irreducible over Q; the parametrization was checked exactly over Q. The v0 of the mod-31 tableaux is the reduction of
   one of them at a prime of degree 1 over 31 (a simple root of P16 mod 31).
3. [M] The middle-block test of [O] (Prop. 3, `mid.h`) does **not** exclude these 16 points: it passes for F_p-points
   of the orbit (10 of the 21 points at 31..109, at 31, 43, 47, 59, 79, 107, 109; Section 3). But [M] **these points are
   v0 of an end of type A only at q = 31**: none of the 18 F_p-points of the orbit at the 9 other primes 43..109 is the
   v0 of any end in the lists of [O] (any scale) (`isA.cpp`, `logs/isA_all.log`).
4. [M]+[H] **The ends of the mod-31 pair belong to a family whose v0 (unit scale) lie on a rational plane cubic**
   (Section 4): pattern of the stages 5..12 `4:1 4:2 5:b 5:c 6:c 6:0 7:d 7:*` (b != 2). Fitted at 12 primes and
   confirmed at 83, 89, 97 (every point of the lists lies on it) [M]; that this is the family in characteristic 0 is
   [H]. Its closure F (a surface in P^4, scale included) is cut out by five quartics, checked exactly to vanish on the
   parametrization [X].
5. [X] **No point of the self-pair orbit lies on F's plane at any scale** (`orbit_vs_family.py`, `exc_primes.py`):
   the resultant N = Res_x(P16, Res_s(e1,e2)) is nonzero, and its prime factors below 3000 are 2, 3, 5, 7, 11, 13, **31**,
   1153. This is the exceptional-prime pattern of `order16_30b`.
6. [X] (given item 4) **There is no A-A pair with a = 0 and (H) whose two v0 both lie on F, in characteristic 0**
   (self or not; Section 5; `aa_proj.py`): the bihomogeneous system in P^4 x P^4 (five quartics at each end and the six
   bilinear equations) has no point over the algebraic closure of F_37 (also F_43, F_65521), hence none over Q-bar
   (the variety is proper over Z). Control: modulo 31 it has exactly one point, the v0 of the 32 tableaux.
   So **the mod-31 tableaux are an accident of the prime 31 inside this family**, and their family does not give a
   27-stage method in characteristic 0 (under Props. 1-3 of [O], (H), a = 0 and item 4).
7. [M] Left end in F, right end of any type A (a = 0, (H)): the system is finite in characteristic 0 (msolve), and
   of its 38 F_p-points at the 19 primes 31..113 that have such points, the right v0' is the v0 of an end in the lists
   only once: at 31, the known pair (`a_family_any.py`, `afany_points.py`, `logs/afany_isA.log`).
8. [M] **Warning about [O2], Prop. 2.** At all 32 tableaux the six polynomials W', tW', JW' (left end, in the reflected
   variable) have rank 6 (`check_W.py`, `logs/check_W.log`); (a) fails, and e_27 is in E_8 and e_1 in hat-E_8
   (`check_b.py`), consistent with exception (b). So the filter proposed in [O2], Section 8, item 2 ("keep only ends
   with rank <= 5") would discard these tableaux; it must not be used without treating (b). Also: E_8 has dimension
   20 here, so E_8 + <e_27> = E_8.

9. [M] (second round, Section 7) **A-A pairs with a != 0 and (H), both ends in F:** the system (three orthogonality
   equations, a_1 = g a_0, a_2 = g a_1, a_0 != 0) is finite (eliminant degree 760). Its 29 F_p-points at 12 of the 35
   primes 31..229 (none at 31) all fail the middle-block test of [O] for every (w, w') in F_p^2, and already the
   condition "W in L" ([O] Prop. 3) has no solution (w, w') over the algebraic closure of F_p at any of them.
10. [M] The plane of item 4 is {f''(1) = 0, f(1) = f'(1)} at unit scale. In one realized end (q = 43) the functional
   f(1) - f'(1) enters the order-5 row functionals at stage 9 (old node c) and f''(1) at stage 10 (node 0). The plane
   alone does not suffice for item 6 (with only its quartic the system of item 6 has points mod 37); the cubic is needed.
   Proving the family was not achieved (Section 7).

**What this covers** (within Props. 1-4 of [O], unchecked): pairs with both ends of type A, (H) at both ends, a = 0,
and either (i) both v0 on F [X, family H], or (ii) v0' = v0 and v0 on F's plane [X, family H]; with [M]-evidence also
(iii) self pairs with any type-A ends (item 3), (iv) one end in F, the other any type A (item 7), (v) both ends in F
with a != 0 (item 9). All pairs, with or without (H), were already searched modulo primes with Prop. 3 by [O]
(`brute`, `matchf`, 17 primes; the hits other than the 31-pair are artifacts, [O3]); that is the only evidence for the
cases below.
**Not covered exactly:** A-A pairs with a != 0 outside item 9 ([O], Section 6: the four equations, now proved under
(H), leave a finite set that exists in characteristic 0; the middle block must decide); A-A pairs without (H) (a_{13,12} x_12 != 0 at an
end); A-A with a = 0 when neither end is in F and v0' != v0; pairs with an end of type B; ends with dim T_6(12) > 2;
ends with nodes or functionals outside F_q (for the [M] items); the other type-A families exactly (only the family of
the 31-pair was interpolated).

## 1. The six equations [P]

Let x be the column of T_5(11) with polynomial v0, and x_o = A x (polynomial o, vanishing on the stages 1..12). Let y
be the row of T'_5(11) with polynomial v0', and y_o = y A (polynomial o' in t', vanishing on the stages 16..27).
(H): x_o vanishes on 1..13 (that is, a_{13,12} x_12 = 0) and y_o vanishes on 15..27.
For a column in E_k with polynomial f and a row in hat-E_l with polynomial g, k + l <= 14, the product is B(f, g)
(order 15; [O], Section 3).
- A x_o, A C x_o, A A x_o vanish on 1..14 and y_o vanishes on 15..27, so their products are 0: B(Jo, o') =
  B(J(to), o') = B(J^2 o, o') = 0 (degrees 7+6, 8+6, 8+6 <= 14). J(to) = tJo - J^2 o, so this is o' orthogonal to
  Jo, tJo, J^2 o.
- C^k x_o and y_o overlap only at stage 14: B(t^k o, o') = y_14 c_14^k x_14 for k <= 2 (6+k+6 <= 14). So a_1^2 =
  a_0 a_2 (the fourth equation of [O]), and a = 0 if and only if x_14 y_14 = 0.
This is the hypothesis "T_6(13) = <o>" that [O] mentions, reduced to what is used.

## 2. Self pairs: the orbit of 16 points [X]

`selfpair.py`: the six quadrics B(h, Jv) for v = v1 t + ... + v5 t^5. B(to, o) = B(o, o)/2 (reflection), so five are
distinct. msolve over Q, chart v5 = 1 (`selfpair_ms.py`, `tmp/self5_P.out`): a rational parametrization with eliminant
P16 of degree 16 in x = v4.
- `points.py` checks exactly over Q that the parametrization satisfies all quadrics modulo P16 (sign of msolve's
  formula determined this way), and that P16 is irreducible.
- No solution with v5 = 0 and degree 16 in each chart, modulo 65521 (exact Groebner bases mod p). Since the quadrics
  are homogeneous, the variety is proper over Z; its fibre at 65521 is finite of length 16, so the fibre over Q is
  finite of length at most 16 [P, standard]. The 16 exact points are therefore all of it.
- disc(P16) contains 31 to the first power (and 1153^2 etc.); the double root mod 31 is x = 28. The tableau point
  v0 = 2t+18t^2+4t^3+2t^4+t^5 (mod 31, x = 2) is a simple root.
- Roots mod p (`logs/points.log`): F_p-points exist at 31, 43, 47, 59, 67, 71, 73, 79, 107, 109 and not at 17..29,
  37, 41, 53, 61, 83, 89, 97, 101, 103, 113.

## 3. Middle block and type A at the orbit points [M]

- `selfmid.cpp` (uses the unchanged `mid.h` of [O]): for an F_p-point v0, all (w, w') in F_p^2 (w = c_12 of the left
  end, w' of the right end), L = <Jv0, (t-w)v0, tJv0, t(t-w)v0, J^2 v0>, U = <Jv0, (t-w)v0> ([P]: A and C - c_12
  map T_5(11) into T_6(12), and A, C map U into L; dim L = 5 by [O], Prop. 2). Control: at 31 it passes for
  w' in {13, 19} (the roots of w^2-w-1) and every w, which contains the tableaux' (16, 13). In all it passes for 10 of
  the 21 F_p-points (two at 31, 59, 79; one at 43, 47, 107, 109), each time with 4(q-1) pairs (w, w') (`logs/isA_all.log`,
  second part). So Prop. 3 alone does not exclude the orbit.
- `selfpair_point2.py` (exact over F_p by interpolation): with W = ann_B(L'), the conditions "W in L" and "rank
  <W, tW, JW> <= 5" (item 8 shows that the latter is not necessary) leave solutions at every point tested, including
  the controls. Not used further.
- `isA.cpp`: is a given v0 (any scale) the v0 of a type-A end in the lists `~/rk_order15_27/e/l{q}_{3,4}.txt` of [O]
  (merged mode, a superset of the ends with nodes and functionals in F_q)? At 31: yes for the tableau point (28 ends, all of the
  pattern of item 4), no for the two other points at 31. At the 18 points of 43..109: no (`logs/isA_all.log`).

## 4. The family of the mod-31 ends [M]+[H]

`fam.cpp` lists the type-A ends with the path `4:1 4:a 5:b 5:c 6:c 6:0 7:d 7:*` (orders and unit-scale nodes of the
stages 5..12; node of stage 8 = node of stage 9, node 0 at stage 10) and their unit-scale v0. Two subfamilies: a = 2
(and b != 2), and a = b. The 31-pair is in the first (a, b, c, d) = (2, 11, 20, 8).
- a = 2, b != 2 (`planecurve.py`, `liftforms.py`): v2 = 3 v4 + 8 v5, v3 = -3 v4 - 6 v5, and the cubic
  v5^3 + 35/36 v4 v5^2 + 59/192 v4^2 v5 + 1/32 v4^3 + 11/36 v1 v5^2 + 5/24 v1 v4 v5 + 1/32 v1 v4^2 = 0
  (rational in tau = v4/v5). Fitted at 31..79 (12 primes; the lift by CRT and rational reconstruction is the same with
  10 or 12 primes), all points of the lists at 83, 89, 97 lie on it. The four points with b = 2 lie off it (separate).
  Control: the tableau v0 lies on it at scale 26 (`orbit_vs_family.py`, last lines).
- With the scale s (v_j = u_j s^-j): the closure F in P^4 is contained in the zero set of five quartics G_1..G_5
  (msolve elimination over Q, `implicit.py`, `tmp/impl_0.out`; `aa_proj.py` checks exactly that they vanish on the
  parametrization). Only this direction is used.
- a = b subfamily: one quadric 8v1v2+24v1v3+42v1v4+60v1v5+4v2v3+12v2v4+21v2v5+2v3v4+6v3v5+v4v5 = 0 (lifted, checked at
  89, 97) and no other forms up to degree 3; a curve of higher degree. Not used.

## 5. A-A pairs with a = 0 in the family [X given Section 4]

`aa_proj.py p`: G(v) = 0, G(v') = 0 and the six bilinear equations B(h(v), Jv') = 0, in the 25 affine charts of
P^4 x P^4, msolve mod p. p = 37, 43, 65521: every chart empty. p = 31: one point, v = v' = the tableau v0.
Argument [P]: the system is bihomogeneous with integer coefficients, so its zero set is proper over Z; a point over
Q-bar would reduce to a point over the algebraic closure of F_37. Degenerate points (s = 0, s = infinity, Q(tau) = 0)
are included in the closure, so nothing is lost.
Also `aa_family.py` (affine, with s s' Q Q' != 0): empty mod 37..101, 1153, 65521; one reduced point mod 31.

## 6. Plan for the rest

1. **Prove the family** of Section 4 (derive the plane and the cubic from the stage structure
   `4:2 5:b 5:c 6:c 6:0 7:d`, with Lemma 1 of `../../quadratic/lower/NOTES.md`); this makes items 5 and 6 exact. A
   check: the plane does not involve b, so it should come from the opening (stages 2-6).
2. **All type-A families:** group the type-A ends of the lists by pattern (generalize `fam.cpp`), fit each family's
   unit-scale curve and its quartics (or other implicit equations) as in Section 4, and run `aa_proj.py` for every pair
   of families (a = 0, (H)). Each test takes seconds; the fit is the work. High-degree families (as a = b) need either
   an explicit parametrization from the stage structure or more points (larger q).
3. **a != 0:** under (H) the four equations of [O] hold (Section 1) and are not overdetermined; the middle block
   (C_Y diagonal, A_Y strictly lower triangular, [O] Prop. 3) must be written as polynomial equations (Section 3 of
   [O3] has the linear part) and added to the same properness test.
4. **Without (H)**, type B, dim T_6(12) > 2: as listed in [O2], Section 2.
5. Do not use [O2]'s rank filter (item 8) without exception (b).

## 7. Second round: towards a proof of the family; a != 0 in the family

**The plane [M].** f''(1) and f(1) - f'(1) (on V_5, unit scale) span the two linear forms of item 4
(2(v2-3v4-8v5) + 6(v3+3v4+6v5) = f''(1); -(v2-3v4-8v5) - 2(v3+3v4+6v5) = f(1)-f'(1)). With the scale c of the end:
v0''(c) = 0 and v0(c) = c v0'(c); the closure of "plane at some scale" is the quartic G_1 of `tmp/impl_0.out`.
`planeall.cpp` (`logs/planeall.log`): among the type-A end-list entries with the orders 4,5,5,6,6,7 at the stages 6..11,
the plane holds for most of those with node 2 at stage 6 and a node 0 (q = 59: 2973 of 3199), for a third of those
with node 2 and no node 0, and rarely otherwise. So it is a structural fact whose exact hypotheses are not known.
`rowfun.py` (`logs/rowfun_q43.log`; realize_end of [O3] at q = 43, path 4:2 5:7 5:6 6:6 6:0 7:10): dim M_5(s) (order-5
row functionals on the stages 1..s) = 0, 0, 1, 2, 3, 4, 4 for s = 5..11; f(1)-f'(1) lies in M_5(9), f''(1) in M_5(10).
**What a proof needs** [P, partial]: for a stage s of order j >= 5, U_s(5) = U_(s-1)(5) cap ker nu_s; for a new node x,
nu_s must vanish on J U_(s-1)(j-1) + (t-x) U_(s-1)(j-1) (R1, R2 of Section 3 and the row of stage s). For an old node x,
(t-x) acts on the larger space of polynomials of columns vanishing on the stages before s except those with node x; for
node 0 (stage 10) this space contains polynomials with a constant term, and I could not determine it from the U-spaces
alone. Stage 6 is then forced (nu_6 unique modulo delta_1), and nu_7 is determined by b; the conditions at the stages 8,
9 (old node c) and 10 (node 0) should give c as a function of b and the plane. This is the remaining work: carry the
stages 6..11 through symbolically in b, with the old-node spaces computed from the system (as `modq.Sys2.rowspace` does
over F_q), over Q(b) or with b and c as unknowns and the admissibility conditions as equations.

**a != 0 in the family [M]** (`aa_family_a1.py`, `msp_points.py`, `pairmid.cpp`, `a1_driver.py`; workstation
`a1run.sh`; `logs/a1_family_middle.log`). Eliminant degree 760 (756-759 at 31, 37, 79, 149, 163). F_p-points: 0 at
31..73, 97, 107, 109, 137, 149, 151, 167, 179, 181, 199, 211, 229; 2-6 at 79, 89, 101, 103, 131, 139, 157, 163, 173,
191, 223, 227 (29 in all, in pairs exchanged by the reflection). For each, `pairmid` tests all (w, w') in F_p^2 with the
middle block of [O] (`mid.h`): 0 pass. Control: `pairmid 31` on the tableau pair passes 120 (w, w').
`pair_E1.py` (exact over F_p by interpolation, w and w' in P^1 over the algebraic closure): rank B(L, L') <= 3 has no
solution at any of the 29 points (`logs/a1_family_E1.log`); control: solutions at the tableau pair mod 31.
Not exact in characteristic 0: the points tested are those over F_p only, and the system is affine (a_0 != 0).
An exact version (proper system with W in L written with a kernel in Gr(2,5), `aa1_proj.py`) has 16 variables per chart
and 1000 charts; one chart did not finish in a minute, so it was stopped.

**(H) at the tableaux.** (H) holds there because a_(13,12) = 0 and a_(16,15) = 0 (x_12 = 1, y_15 != 0). Whether (H)
can be forced in general (for example by exchanging uncoupled stages) was not examined.

## 8. Files and reproduction

Programs (this folder): `endspaces.py` (T_k(s) of a tableau over F_q, both ends), `check_L.py`, `check_six.py`,
`check_W.py`, `check_b.py` (controls at the tableaux of [O3]); `selfpair.py`, `selfpair_ms.py`, `msparam.py`,
`points.py` (Section 2); `selfmid.cpp` + `mid.h` (unchanged copy from [O]), `isA.cpp`, `selfpair_point2.py`
(Section 3); `fam.cpp`, `curvefit.py`, `planecurve.py`, `liftforms.py`, `implicit.py` (Section 4);
`orbit_vs_family.py` (first part only; the second resultant is slow), `exc_primes.py`, `aa_family.py`, `aa_proj.py`,
`a_family_any.py`, `afany_points.py` (Sections 0, 5); `planeall.cpp`, `rowfun.py` (needs `modq.py` of [O3] in the
same folder), `aa_family_a1.py`, `msp_points.py`, `pairmid.cpp`, `a1_driver.py`, `pair_E1.py`, `aa1_proj.py` (Section 7).
`tmp/`: generated msolve inputs and outputs (not to be committed; `tmp/self5_P.out`, `tmp/selfpair_polys.pkl`,
`tmp/impl_0.out` are inputs of later steps and are regenerated by `selfpair.py tmp`, `selfpair_ms.py`, msolve -P, and
`implicit.py` + msolve -e 3).
`logs/`: `points.log`, `check_*.log`, `endspaces_t1.log`, `isA_all.log`, `afany_points.log`, `afany_isA.log`.

    python3 selfpair.py tmp && python3 selfpair_ms.py 0 && msolve -f tmp/self_chart5_c0.ms -P 1 -o tmp/self5_P.out
    python3 points.py 31 43 47            # exact check of the parametrization, F_p-points
    clang++ -O2 -std=c++17 selfmid.cpp -o selfmid && ./selfmid 31 2 18 4 2 1
    ./isA 43 l43_3.txt l43_4.txt -- 41 9 4 34 1        # end lists of [O], on the workstation in ~/rk_order15_27/e
    python3 exc_primes.py; python3 implicit.py 0 && msolve -f tmp/impl_c0.ms -e 3 -g 2 -o tmp/impl_0.out
    python3 aa_proj.py 37; python3 aa_proj.py 31        # result; control

Every step above runs in seconds on one core. Failed: `halves` of [O] for q = 127, 131 (to test more primes) stopped
at stage 9-10 under memory caps of 4 GB and 11 GB (resident memory was not recorded); 163..197 under 4 GB. Not needed
for the results above.
