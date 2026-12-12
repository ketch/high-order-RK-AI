# Check of the order-30 method with 100 stages (`realization/certify30/`): independent second part, join, first part's use

Date: 2026-12-11. Checker B (independent checker for the realization supervisor). Not checked by anyone else.
Labels: [P] proved or checked by hand here; [X] exact computation; [I] interval (ball) arithmetic; [N] numerical; [Q] quoted.

**Item checked.** `realization/certify30/NOTES.md` and its files as of 14:07 on 2026-12-11 (untracked in git). Programs (SHA-1, identical
to `realization/certify28/`): `cert2.py` 564fbd39a505, `pred28.py` 1371d73a0f04, `cgpt_pred_dump.py` 9938891a0408, `make_opening.py`
c76ea317e479, `marks_from_json.py` f56118bc5ab6; data `data/opening30.json` 46bc1f3f35b4, `data/out30/box.json` ff080cf4b92b,
`search/solutions/s100_p30_certify30.txt` 6f13954465dc; inputs `moderate/explicit12/data/u30P_1.json` ac622703d021, `methods/erk30_100_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) 4e27ad956616.
Workstation copy of the repository in a folder of its own; one process per core, memory capped (8-16 GB), peak
resident memory 344 MB.

## Verdict

**Holds.** No correction is needed.

There is an explicit Runge-Kutta method with 100 stages and real algebraic coefficients that satisfies all order conditions of
orders 1 to 30, and 31 b c^30 - 1 = 5.18606580102e-12 +/- 1.5e-24, so its order is exactly 30. The proof uses ChatGPT's certificate
of the 47-stage first part (`cgpt/certify-28-30/predict.py 29`), which was checked in `../certify28_a/` and is used here exactly as at
order 28 with 89 stages (Section 4).

What I did independently of `cert2.py`:
1. **Own certificate of the second part [I].** `own30.py` (python-flint only; it shares no code with `cert2.py`, `ballc`, or
   `../certify28_b/own2.py`) writes the Lemma-A conditions in another form (annihilators by orthogonal projection, and Lemma D
   built into the basis instead of leaving out equations; Section 1). Krawczyk's test passes on 271 equations, uniformly in the
   certified mark balls (radius up to 1.02e-587), on cert2's slice (my box overlaps cert2's `box.json` in all 425 coordinates, midpoints
   1.6e-547 apart) and on a slice of my own (another point of the family, 4.3e-60 from cert2's).
2. **Own linear system, own join [I].** From the certified box I build the 53-stage linear system by LOWER Lemma 1 and the 100-stage
   tableau by Theorem E with my own code; (H1)-(H3), front e = 14, and all 65535 words of length <= 15 are consistent; every
   (j+1) b c^j - 1, j < 30, contains 0, and 31 b c^30 - 1 = 5.18606580102e-12 +/- 1.49e-24 (the value of NOTES). The exported
   `tableau.txt` lies in my tableau enclosure, widened by its 150-digit printing error.
3. **Tree conditions through order 30 by spans [I per element, N for completeness]** on my tableau enclosure, and a power-series test
   [N] on `tableau.txt` at 150 digits: orders 1-30 consistent, order 31 fails. Negative controls fail as they should.
4. **First part:** `pred28_exact.json` regenerated with the unchanged programs is byte-identical to `certify28/data/pred28_exact.json`
   (SHA-1 1df1e1c1c63b), and `opening30.json` regenerated is byte-identical to the stored one.

Minor remarks (no change of a statement needed) are in Section 7.

## 1. Notation and the formulation of `own30.py`

As in `../../certify28/NOTES.md`, Section 1, and BUILD = `../../nonlinear/build/NOTES.md`. P_j: polynomials of degree <= j in s;
J: integration from 0; a functional on P_j is stored by its moments nu(1), ..., nu(s^j). L(j): the functionals of the available rows
of order >= j; U(j) = {p in P_j : nu(p) = 0 for nu in L(j)}. o, y, f: order, node, functional of a new stage. e = 14, I = 8, n = 14,
g = 7 marks 0, a, a r_1..a r_5; d: time scale of the second part.

- **Opening lists.** For each j >= 7 a subset of the opening rows of order >= j, chosen greedily (rows of highest order first) and
  certified independent by a regular Gram matrix [I]; sizes 6, 4, 2, 1, ... for j = 7, 8, 9, 10, ... . With the exact dimensions
  dim U(7), U(8), U(9) = 2, 5, 8 of `exact_opening.py` [X] (rerun, Section 4) the annihilator of my subset is the annihilator of all
  opening rows of order >= j. My subsets differ from cert2's `BASE[j]` (cert2 leaves out the order-9 row at j = 7, 8; mine keeps it
  and leaves out another row), which checks NOTES Section 4.1, item 3, first bullet, in another way.
- **Annihilators by projection.** For a list M of r functionals on P_j: G = M M^T (certified regular on the box, so M is independent),
  projector P = 1 - M^T G^(-1) M onto U(j); basis P e_i for a set T of monomials chosen once by pivoted Cholesky at the start point
  and then frozen; independence of every basis certified on the box (regular Gram matrix) [I].
- **Stage equations.** If o - 2 < 7 or dim U(o-2) = 0: f(J p) = 0 and f((s-y) p) = 0 for p in the basis of U(o-1). Otherwise
  (Lemma D): basis of U(o-1) = {J g_1, .., J g_m} + {P e_i : i in T'}, g_l a basis of U(o-2), |T'| = dim U(o-1) - m; equations
  f(J p) = 0 for the whole basis and f((s-y) p) = 0 only for p = P e_i, i in T'. **No equation is left out by a choice of monomials.**
  At a zero: J g_l lies in U(o-1) by the inclusion lemma (`../../certify28/NOTES.md`, Section 3, checked in `../certify28_b/`), the
  basis is certified independent with dim U(o-1) elements, so (A_J) holds in full; Lemma D gives f((s-y) J g_l) = 0; with the
  equations on the P e_i, (A_s) holds in full. This is valid for any m, so it covers m = 2 (new stages 13 and 18) directly.
- **Chain.** psi_I(s^i) = d^(-i) int_0^1 pi(u) (1-u)^i du, pi(u) = prod over the marks of (u - m) (Theorem E's psi(f) =
  int_0^1 pi(1-t) f(t) dt in the unit of the second part; computed through the substitution u = 1-t, another route than cert2's);
  psi_i(p) = psi_I(p prod_(u>i) (s - x_u)). Equations: psi_0 kills U(e); psi_1 J kills U(e); psi_i J kills the annihilator of
  L(e) + <psi_1..psi_(i-1)> on P_e for i = 2..7. The 15 functionals L(14) + psi_1..psi_7 are certified independent on P_14 [I], so the
  condition of chain stage 8 holds without an equation.
- **Unknowns**: the 425 coordinates of cert2.py (d, a, x_1..x_8, and y, f(1..s^o) per new stage), so that the boxes can be compared.

Counts (`logs/own_theirs.log`): 271 equations = 246 - 10 + 35; the stages where Lemma D enters and the numbers m (2: 1, 5: 1, 9: 1,
13: 2, 14: 1, 18: 2, 19: 1, 24: 1) agree with `c30.log`. At the midpoints of cert2's box my equations are at most 6.0e-522.

## 2. Krawczyk tests of `own30.py` [I]

Own forward-mode derivatives (class V), own Gauss elimination in balls, Krawczyk operator K = -Y F(x0) + (1 - Y F'(X)) [-r, r] with
Y the inverse of the midpoint Jacobian, F'(X) on the whole box with the marks as balls; test max |K_i| < r. 2000 bits.

| run (`logs/`) | slice | radius 1e-150: image, norm of 1 - Y F'(X) | radius 1e-200 | comparison |
|---|---|---|---|---|
| `own_theirs.log` | cert2's 154 fixed coordinates at the exact 120-digit decimals of `box.json` | 9.07e-198, 9.07e-48: passed | 9.07e-298, 9.07e-98: passed | all 425 coordinates overlap cert2's box; midpoints 1.6e-547 apart |
| `own_own.log` | own 154 coordinates (complete pivoting of the row-normalized Jacobian at 60 digits; 13 of the 271 active coordinates differ from cert2's), fixed at cert2's midpoints rounded to 60 digits | 8.41e-198, 8.41e-48: passed | 8.41e-298, 8.41e-98: passed | another zero, 4.3e-60 from cert2's |

Marks: `pred28_exact.json` (regenerated, byte-identical to certify28's), loaded as exact decimal midpoints plus their radii; Newton
with the marks at their midpoints (floor 1e-560), Krawczyk and everything after it with the marks as balls.

On each certified box [I] (both runs give the same numbers to the printed digits):
- every list L(j) and every basis of U(j) used is independent; every functional of L(o-1) kills every basis vector of U(o-1),
  J g included (all balls contain 0, largest 7.4e-261; the inclusion lemma at the zero);
- the 15 functionals of the last chain list are independent on P_14;
- the linear system of the second part, built by my implementation of LOWER Lemma 1 (A-row g + m A, zt = f(1) + m zt, row
  delta - m, m = p/(y - c)): 53 stages (15 + 30 + 8); every division by y - c_s certified (smallest |c_s - y| 4.49e-5 in the unit of
  the second part); A zt = C zt contains 0 at every new stage; all overdetermined combinations contain 0 (<= 1.9e-242); no division
  by zt (smallest |zt| 1.14e-15, only reported);
- front e = 14: 15 rows of order >= 14 independent on P_14 (certified solves; coefficient rows H_0..H_14);
- (H3): all 53 entries of rho nonzero (smallest 5.17e-14); no physical node 1 - d c_s is a mark (1.55e-3); marks distinct (0.0565);
  equal nodes only inside the opening, (5,4), (7,6), (14,13), (15,12); other physical nodes >= 3.55e-5 apart;
- [I, consistency] all 65535 words w of length <= 15: for every new row, chain row, rho C^i (i = 0..8) and H_q,
  r w(A, C) zt - nu(w(J, t) 1) contains 0 whenever |w| <= the order of the row (order e+1 = 15 for rho C^i, i <= 7, (H2); order e
  for rho C^8, (H1)); largest 5.3e-231. Control: rho C^8 on words of length 15 (not required) fails for some word (lower bound 3.9e-11).

All of these agree with the numbers of NOTES Section 5.2.

## 3. The join and the tree conditions

### 3.1 How order 30 follows from the certified pieces [P]

1. *First part* (ChatGPT's certificate, checked in `../certify28_a/`): a 47-stage method of dense order n = 14 whose stages 1, 32,
   43-47 (0-based [0, 31, 42..46]) have stage errors O(h^15) or smaller at the distinct nodes 0, a, a r_1..a r_5. Its enclosure is
   `pred28_exact.json` (Section 4).
2. *Second part*: by Section 2, a zero of my system exists in the box, uniformly in the marks. At that zero, stage by stage: (A_J)
   and (A_s) hold in full (Section 1), so each new stage exists by LOWER Lemma 1 (node different from all earlier nodes, certified);
   the chain stages exist by the chain equations and the independence of the last list; rho_i (C - x_i) = rho_(i-1), so rho = rho_8
   satisfies (H1) and (H2) (BUILD, Section 4, Lemma D, proof); the second system is admissible at e = 14 (front, certified); (H3) holds.
3. *Theorem E* (BUILD, Section 3; checked in `../../checks/nonlinear/CHECK.md`) with n = 14, g = 7, I = n + 1 - g = 8, e = 14 <= n
   (e <= n is what the proof uses: p = n + e + 2 <= 2n + 2), gives an explicit method of classical order p = n + e + 2 = 30 with
   s0 + g' + n2 = 47 + 0 + 53 = 100 stages, i.e. b Phi(t) = 1/gamma(t) for every rooted tree with at most 30 vertices, in particular
   (j+1) b c^j = 1 for j < 30. The coefficients are rational functions of the zero, the marks and the opening, which are real
   algebraic (regular zeros of polynomial systems with real algebraic data; opening exact over Q(k)(sqrt disc)).
4. 31 b c^30 - 1 excludes 0 [I], so the order is exactly 30.

The tableau tests below are consistency checks of this argument and of the join code; the proof is items 1-4.

### 3.2 Own join [I] (`own30.py`, end; `logs/own_theirs.log`, `logs/own_own.log`)

Written from Theorem E's construction: Y0 from the dense rows of the first part (physical A = a * A of the first part), Y = Y0 plus the
Lagrange correction at the 7 marks, F at the marks, F_pi its interpolant; second-part stages in reverse order with physical nodes
1 - d c_s, z_s = rho_s / pi(X2_s), w = y(J F_pi) + A2 G with y(q)_s = sum_q d^(-q) H_q[s] <(1-t)^q q>, U_s = Y(X2_s) + w_s/z_s,
G_s = z_s (k_s - Y'(X2_s) - F_pi(X2_s)); b from Y(1) + <F_pi> + b2 G. Every stage row was checked to involve only earlier stages.
Result: 100 stages, strictly lower triangular, largest radius 1.5e-232, max|a| 1.46e28, max|b| 1.82e10; **(j+1) b c^j - 1 contains 0 for
j = 0..29 (largest 2.9e-233); 31 b c^30 - 1 = [5.18606580102e-12 +/- 1.49e-24], certified nonzero.** The same on my own slice.

`compare30.py` (`logs/compare.log`):
- in `pred28_exact.json` the nodes of the mark stages [0, 31, 42..46] contain 0, 1 and the five mark ratios (first-part unit;
  largest |node - mark| 5.8e-301), so the mark stages are the evaluations at the marks that the join uses;
- `search/solutions/s100_p30_certify30.txt`: largest distance from my enclosure 4.9e-150 relative to max(1, |entry|), and every 150-digit
  entry lies in my ball widened by its printing error (so cert2's join and mine give the same method);
- `search/solutions/s100_p30_certify30.txt` (stored numerical method): 4.95e-80, as in NOTES.

### 3.3 All tree conditions by spans [I per element, N for completeness] (`own_trees30.py`, `logs/trees3.log`)

Own code, on my tableau enclosure, 1200 bits. For a tree t = [t_1..t_m] put v(t) = gamma(t) Phi(t) = |t| prod_i A v(t_i); the condition
is b.v(t) = 1. Pairs (vector, target) in K^(s+1) with componentwise products (x, a)(y, b) = (xy, ab), which are bilinear, so linear
combinations keep the right target: F_0 = <(1, 1)>, T_k = {(k y, tau) : (y, tau) in F_(k-1)}, F_w = sum_j (A T_j) * F_(w-j); all
conditions of order k hold iff k b.y = tau on F_(k-1). Each F_w is spanned by 112 generic elements (random integer combinations;
generic points of the image of an irreducible variety span its linear span); bases are chosen at the midpoints with every stage
coordinate scaled by a power of 2 (complete pivoting, threshold 2^-650; the same result with 2^-500). **Every** generated element is
tested in balls.

| order | 1-15 | 16-18 | 19-30 | 31 |
|---|---|---|---|---|
| dim F_(k-1) | 1, 1, 2, 3, 4, 6, 8, 11, 14, 17, 20, 24, 28, 33, 39 | 46, 54, 61 | 66, 71, 76, 80, 83, 86, 89, 92, 94, 96, 98, 99 | 100 |
| smallest accepted / largest rejected pivot | >= 7.0e-12 / <= 1.8e-220 | >= 3.0e-30 / <= 7.1e-242 | >= 3.5e-38 / <= 4.1e-228 | |
| all 112 defects contain 0 | yes (largest 4.7e-229) | yes | yes (largest 7.1e-239) | **no**: a defect >= 8.8e-27 |

The dimensions equal those of `ballc.trees` in `c30.log` at every order. Earlier runs without the scaling of the stage coordinates
(`logs/trees.log`, threshold 2^-400; `logs/trees2.log`, 2^-650) rejected one genuine direction (pivots 1.3e-141 at order 20, then
about 1e-24 smaller per order), so their dimensions were one too small from order 20 (resp. 23) on; that only shrinks the test, and
with the scaling the gap is at least 1e-190 at every order. Superseded; kept for the record.

### 3.4 Power series at 150 digits [N] (`series30.py`, `logs/series.log`)

Own code: `tableau.txt` (cert2's exported midpoints, 150 digits) applied to three random nonlinear systems in dimension 3 (polynomial
terms and reciprocals of linear and quadratic forms, so derivatives of every order occur) as truncated power series in h, against the
Taylor series of the exact solution (Picard iteration), mpmath at 150 digits. Relative defects of the coefficients of h^1..h^30:
<= 2.1e-118, 4.7e-114, 5.9e-114; of h^31: 2.1e8, 3.8e12, 3.6e10 (fails). (One random combination of the conditions per order.)

## 4. The first part and the opening

- `firstpart.sh` (`logs/firstpart.log`, `a16.log`, `b16.log`, `pred_dump.log`, `pred28_exact.log`): steps `seed16` and `pred` of
  `certify30/run.sh`, unchanged programs: ChatGPT's predictor certificate rerun (inputs with the git blob hashes of the index), seed
  enclosure, `pred28.py`. **`pred28_exact.json` is byte-identical to `certify28/data/pred28_exact.json`** (SHA-1
  1df1e1c1c63b1f45d8d94ed01540eede47487470). Mark radii 8.7e-603 to 2.6e-602 (x_1..x_4) and 1.02e-587 (x_5), tableau radius 5.8e-293.
- That file is the repaired (v3) version of `certify28/NOTES.md`, Section 5.7; the first-part checker found ChatGPT's certificate
  correct (`../certify28_a/CHECK.md`, Section 1) [Q], and the supervisor checked that the balls of this file contain that checker's
  own first part [Q, `certify28/NOTES.md`, header]. My certificate uses the file's balls (midpoint decimals plus radii), so it holds
  uniformly in them.
- `opening.sh` (`logs/opening.log`): step `open30` of `run.sh`; `opening30.json` regenerated **byte-identical** to
  `certify30/data/opening30.json`; `exact_opening.py`: quintic irreducible, disc not a square, all 1023 words through length 9 exact,
  U(7), U(8), U(9) of dimensions 2, 5, 8 spanned by the listed polynomials, the identity s b - 2 J b = L0 u + L1 s u + L2 J u [X].
  These are hypothesis (a) of the inclusion lemma. My program also checks it in balls for its own subsets (`own_theirs.log`, line 3:
  J U_0(j-1), s U_0(j-1) killed by the functionals of order >= j, j = 8, 9, 10; consistency).

## 5. Negative controls

- `own30.py`, cert2's slice, box 1e-150, 1e-40 added after Newton (`logs/controls.log`): to equations 1, 90, 180, 236, 250, 271
  (236 is the last stage equation, 250 and 271 are chain equations, 271 the last one), to mark ratios 1, 3, 5, and to one coordinate
  of the center: **all 10 rejected** (images 1.0e-40 to 3.4e-21 against the radius 1e-150); unchanged, the test passes.
- `own_trees30.py` (`logs/trees.log`, `trees2.log`): one entry changed: a_100,99 + 1e-100, a_60,30 + 1e-150, a_100,50 + 1e-150,
  a_100,1 + 1e-200 (order 2 fails), a_30,10 + 1e-200 (an entry inside the seed; order 18 fails), b_50 + 1e-150, b_1 + 1e-200 (order 1
  fails). (In `trees.sh` the controls written "0,50" and "0,1" were meant for b but changed a_100,50 and a_100,1; `trees2.sh` has the
  b controls.)
- `series30.py` (`logs/series_ctl.log`): a_100,99, a_47,20, a_60,59, b_100, b_5 changed by 1e-40: defects above 1e-50 at order 2
  (a) or 1 (b). The first controls in `series.sh` used 1e-120, below the 150-digit noise of the test, and showed nothing (and "0,100"
  was a mistyped index); superseded by `series_ctl.sh`. `logs/series_ctl_try1.log`: a first run whose filtered output was empty.
- The certify30 agent's own controls: `ctl30.log` read, matches NOTES Section 5.4 (all 16 perturbations rejected, unchanged passes).

## 6. Statements of NOTES checked against the logs

Every number of NOTES Sections 2, 3 and 5 that I compared agrees with `c30.log`, `ctl30.log`, `t30.log`, `pred28_exact.log`,
`forest30.log`, `series30.log` or with my own runs: 271 equations (246 - 10 + 35), the Lemma-D stages and monomials, the six minor
values, the QR gap (8.8e-21 / 7.5e-61), Newton distance 1.06e-120, Krawczyk images 1.99e-236 / 1.99e-336, smallest physical node
distance 3.55e-5, smallest |zt| 1.14e-15, |rho| 5.17e-14, node to mark 1.55e-3, marks 0.0565, tableau max|a| 1.46e28, max|b| 1.82e10,
31 b c^30 - 1, 4.95e-80, the trees and series numbers of 5.3, the stage orders of Section 2 (8, 9 x3, 10 x4, 11 x4, 12 x5, 13 x6,
14 x7) and the count 15 + 30 + 8 = 53, 47 + 53 = 100.

Items of NOTES 5.5 ("what a checker must verify"):
1. Programs: SHA-1 identical to certify28's (checked). Nothing in `cert2.py` assumes e = 12 or 19 new stages (read: `BASE[j]` for
   j = 10..e+2, the chain loop stops when the list has e+1 elements, the join uses n0 = K+1 and P = K+e+3, `H` and `JL` run to e,
   the [N] word test indexes psi_I up to e+1+I < e+I+4). The only fixed sizes are those of the opening (15 stages, rows of orders
   7, 7, 8, 8, 8, 9), which is the same opening family.
2. Lemma D for m = 2 [P]: the argument of `certify28/NOTES.md`, Section 3 (coordinates of J g_l on the free monomials, an m x m minor)
   holds for any m; my formulation does not use the minor at all and passes, which confirms it at stages 13 and 18.
3. Section 4.1: (1) the minors are certified by the solves in the Krawczyk test; my program uses no minors of this kind and certifies
   independence by Gram matrices; (2) checked; (3) opening rows left out of `BASE[7]`, `BASE[8]`: correct by the exact dimensions
   (my program uses other subsets and passes); psi_0 not in the chain lists: correct; the chain stops at e + 1 = 15 functionals,
   which I certify independent, so the 8th chain condition holds; (4) slice: any slice is valid, and my own slice also passes.
4. Sufficiency: Section 3.1.
5. First part: Section 4.
6. Independent formulation and tests: Sections 1-3.

## 7. Remarks (no correction needed)

1. NOTES header "Not checked yet" should be updated by the supervisor after the checks.
2. NOTES Section 5.3 labels the tree tests [N]; my span test (Section 3.3) tests every generated element in balls, so per element it
   is [I], with completeness [N]. It does not change any statement.
3. The NOTES call the Krawczyk image "far above the marks' radius"; in my formulation the image is 9.1e-198 / 9.1e-298 at the two
   radii, dominated by the overestimation term (norm times radius), again far above the marks' radius.

## 8. Files

Here: `CHECK.md`; `own30.py` (own certificate, linear system, join), `own_trees30.py` (tree conditions by spans), `series30.py`
(power-series test), `compare30.py` (mark stages; comparison of tableaus); shell scripts `launch.sh` (pinning, memory cap, detached),
`firstpart.sh`, `opening.sh`, `after.sh`, `series.sh`, `series_ctl.sh`, `trees.sh`, `trees2.sh`, `trees3.sh`, `controls30.sh`; `logs/` (all logs, `pids.txt`). Data (regenerable in about 15 minutes; kept on the
workstation in the work folder): `pred28_exact.json`, `opening30.json`, `own_theirs.json` and `own_own.json` (certified boxes with
700-digit midpoints and radii that cover the printing; tableau enclosures with 400-digit midpoints).

Commands, in the work folder on the workstation (a copy of the repository in `../repo`; python-flint 0.9.0 on PYTHONPATH):

    sh firstpart.sh; sh opening.sh
    python3 -B own30.py theirs ../repo/realization/certify30/data/out30/box.json ../repo/realization/moderate/explicit12/data/u30P_1.json opening30.json pred28_exact.json 2000 1e-150,1e-200 own_theirs.json
    python3 -B own30.py own   (same arguments) own_own.json
    sh after.sh            # compare30.py, series.sh, trees.sh, controls30.sh
    sh trees3.sh; sh trees2.sh; sh series_ctl.sh
