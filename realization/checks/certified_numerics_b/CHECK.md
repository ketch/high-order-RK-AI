# Check B of `realization/certified_numerics/NOTES.md` (degree bounds modulo p, calibration)

Date: 2026-12-11. Independent checker B (AI agent), from the statements, with my own code. Not peer reviewed.
Version checked: `NOTES.md` as of 2026-12-11 (451 lines). Nothing in `certified_numerics/scripts/` was imported or
run; its data files were used as input (copies in `data/`, the branch-1 polynomials compared by SHA-256 with
`one_more/order14_24_branches/b1/b1_polys.txt`: identical).
Labels: [P] proved by hand here; [X] my own exact computation over Q; [M] my own computation modulo a prime only;
[N] numerical; [Q] quoted.

Notation (as in the notes): F_i in Z[x_0..x_n] homogeneous; J_Q, J_p the ideals they generate over Q and F_p;
H_J(d) = dim (K[x]/J)_d; X_0, X_p the projective schemes; deg = sum of local lengths of a finite scheme;
m = product of the quantities that must not vanish; I : m^inf = saturation. In (P^1)^n each unknown x_i is
homogenized separately, with the degree of the polynomial in x_i over Q; h(t) = dim (S/J)_(t,...,t) is the
diagonal Hilbert function.

## Verdict

**Holds.** Lemma 1, Corollaries 2, 3, 3' and the multiprojective version are correct, and the warning about
saturations modulo p is correct. The calibration numbers I recomputed (kind B branches 1 and 2, kind A I alpha
and II alpha) agree with the notes in every count and every exclusion. No committed claim of the project uses a
degree of I : m^inf modulo p as a bound over Q (Section 2). I agree that this route is not cheaper for branch 1
of order 14 with 24 stages (Section 4). Corrections: none needed. Two remarks are in Section 5.

## 1. Lemma 1 and Corollaries 2, 3, 3'

**Lemma 1 [P].** I re-derived it. M_d = S_d / J_d (S = Z[x], J the ideal over Z) is a finitely generated
Z-module. M_d (x) Q = (Q[x]/J_Q)_d because Q is flat over Z. M_d (x) F_p = F_p[x]_d / (image of J_d), and that
image is (J_p)_d: it is spanned by the reductions of the products (monomial)(F_i). If M_d = Z^a (+) T with T
finite, then H_Q(d) = a <= a + (number of cyclic factors of T of order divisible by p) = H_p(d). No condition
on p is needed. If some F_i is 0 modulo p, the statement still holds (the bound is only weaker).

The same proof works in every multidegree of a multigraded ring, which gives the (P^1)^n version.

The general statement behind this is the following. The Hilbert function of the fiber at p of the family
Proj(Z[x]/J) -> Spec Z is at least that of the generic fiber, in every degree. Equality holds in all degrees
exactly when no M_d has p-torsion, which is the flat case. So the lemma needs no flatness, which is what
"no lucky prime condition" means. The semicontinuity theorem (Hartshorne III.12.8) does assume flatness, so it is
not the right reference; the elementary argument above is. In the literature on modular Groebner bases, the
inequality "Hilbert function modulo p >= Hilbert function over Q" for homogeneous ideals is, as far as I recall,
stated in E. A. Arnold, "Modular algorithms for computing Groebner bases", J. Symbolic Comput. 35 (2003)
403-419. I did not look this up; a copy would let one cite it, but the proof above does not need it.

**Corollary 2 [P].** For d large, H_{J_p}(d) is the Hilbert polynomial of X_p. This holds also when J_p is not
saturated, because saturation changes the Hilbert function only in finitely many degrees. If X_p is finite, that
polynomial is the constant deg X_p. By Lemma 1, the Hilbert polynomial of X_0 is bounded, so it is a constant
c <= deg X_p. Hence X_0 is finite, and c is the sum of the local lengths over C, since a change of field does not
change Hilbert functions. The affine remark is also correct: dehomogenizing <F_i> gives <f_i>, so the affine chart
of X_0 is Spec Q[x]/<f>, with the same local rings.

**Corollary 3 and 3' [P].** Correct. Each exhibited point has multiplicity >= 1, and the sum is <= D. For 3' the
exactly known points must be different from the zeros in the boxes. In the applications they are, because they
lie at infinity or are the box's own zero counted once.

**Multiprojective version and the chart formula [P].** By Lemma 1 in the multidegrees (t,...,t), and by the Segre
embedding, h(t) is eventually deg X. The notes compute the degree with the chart formula
sum over T of [vdim I_T - vdim (I_T : <x_i, i in T>^inf)]. This formula is correct for zero-dimensional chart
ideals, because saturating by the ideal <x_i, i in T> removes exactly the primary components supported where all
x_i, i in T, vanish.

**Tests [X], [M]** (`lemma1_random.sing`, log `logs/lemma1_random.log`). I used 400 random homogeneous systems
in Z[x,y,z,w]: 3 to 5 generators of degree 1 to 3, with coefficients in [-12,12] so that small primes are often
unlucky. For each I took p = 2, 3, 5, 7 and computed H_Q(d) and H_p(d) for d <= 9, and deg X_0 and deg X_p
whenever X_p is finite.

| outcome | count |
|---|---|
| violations of Lemma 1 | 0 |
| (system, prime) pairs with H_Q(d) < H_p(d) for some d (unlucky primes) | 554 of 1600 |
| pairs with X_p finite | 1522 |
| violations of Corollary 2 | 0 |
| pairs with deg X_0 < deg X_p | 407 |

So the test is not vacuous: unlucky primes are frequent, and they only weaken the bound. In the calibration
systems below, the multigraded inequality h_Q(t) <= h_p(t) also holds for every t, with equality there.

## 2. The warning: "the degree of I : m^inf computed modulo p is not a bound in characteristic 0"

### 2.1 My own examples [X], [M]

`sat_warning.sing`, log `logs/sat_warning.log`, with m = x:

| system | over Q: zeros with m != 0 | modulo 7: degree of the saturation | modulo 11 |
|---|---|---|---|
| S1: y - x^2, x(y-7)(y-1) | 4 | **2** (not the unit ideal, so nothing signals the loss) | 4 |
| S2: y - x^2, x(y-7) | 2 | **0** (unit ideal) | 2 |
| S3: S1 with T x - 1 (Rabinowitsch) | 4 | **2** | 4 |

What happens in S1: modulo 7, the branch y = 7 falls onto y = 0, where y = x^2 forces m = x = 0, so the saturation
removes it. The unsaturated homogenized system S1 has deg X_0 = deg X_7 = 6, so Corollary 2 still holds for it.
The homogenized Rabinowitsch system S3 has a cone of dimension 2 over Q and modulo 7. So it is not finite at
infinity, and Corollary 2 gives nothing for it, as the notes say. **The warning is confirmed.** The same examples
show that a modular count of the saturation can be too small, and not only the unit ideal. A count that agrees at
many primes is still only [M].

### 2.2 Search of the project

I searched `FINDINGS.md`, `stage_bounds.md`, `realization/one_more/`, `realization/checks/` (and the scripts
there) for "satur", `sat(`, `quotient(`, Rabinowitsch variables (`T*m-1`), "vdim"/"mult", "degree ... modulo",
"complete", "at most ... points" and "number of solutions". I read every hit that concerns a count or an emptiness
statement.

| place | what is used | affected? |
|---|---|---|
| `FINDINGS.md`, `stage_bounds.md` | No mention of saturation or of a modular degree as a count. The exact steps of the lower bounds rest on computations over Q. Items 164 and 166 (orders 18 and 17) use row-space membership in Macaulay matrices; there the modular rank is used only in the correct direction (rank_Q >= rank_p) and the kernel is checked over Q (`one_more/order17_32/NOTES.md` Section 6, `order18_35b`). Item 151 (order 16) uses `small_checks.py`, exact. Item 41 uses Groebner bases over Q (`cat10_theory`, check `checks/cat10`). Item 4 is already marked "modulo primes" (msolve caveat). | no |
| `one_more/order14_24_branches/NOTES.md` | I_sat has degree 252 and its b-eliminant degree 97 at 45 primes. The completeness of the b-list is explicitly [M] (Summary, "Status of branch 1", update of 2026-12-11). The exact route (steps 1-3) saturates over Q and does not use the modular degree. FUTURE_TASKS says only "excluded orbit by orbit over Q; exact verification running". | no: correctly labeled. The 45 primes do not make it more than [M], and this note's own example S1 shows why. |
| `certified_numerics/NOTES.md` | The notes under check. They use the modular saturation only for structure (Section 4.1), never as a bound. | no |
| `one_more/order16_30b` (kind A) | `kindA.sing.py` saturates in characteristic 0 (`ring R=0`): the counts 3, 12, 12 are over Q. Kind B uses exact resultants. Class II is labeled [M] for 17 primes. | no |
| `one_more/order14_proof` ... `order14_proof12` (route abandoned, see the update in `order14_proof10`) | **[C0-p]**: "all charts of a closed system are empty modulo one prime" (principle in `order14_proof6` Section 3). This is valid (it is Corollary 2 with D = 0, or reduction of points at a place) only if the system is multihomogeneous and nonvanishing enters only as coordinate charts (first nonzero coordinate = 1), never through `sat` or T m - 1. The saturations I sampled are over Q (`order14_proof3/IIbcurves.py` F4 part, `order14_proof8/sp1.py`, `order14_proof9`, `order14_proof10/el4.py`) or labeled [M]: `order14_proof7/aux7.py` with T·pr - 1 ("Confirmed by computation [M]"), `order14_proof6/N1.py` ("a guide, not a step of the proof"). I did **not** audit every [C0-p] system of this route. | no committed claim (none is in FINDINGS). If the route is revived, each [C0-p] system must be checked to contain no saturation or Rabinowitsch variable. |
| `one_more/order16_29b` l. 232 (degree 112 [M]), `order14_proof2` (66, 45 points modulo 32003), `order14_proof5` (finite sets of 422/2335/2301 points) | modular counts in plans and attempts; not used as bounds | no |
| `one_more/order18_35`, `order18_35b` (228, 318, 411, ... solutions modulo p) | positive controls (the equations are not too strong) | no |
| `realization/checks/` | No CHECK.md uses a modular saturation degree. The hits for "satur" are copies under `checks/order17_exact/tmp/copy/`. `checks/order14_24_a` uses "full column rank modulo p implies full rank over Q", which is the correct direction. | no |

**Result: no committed claim is affected.**

## 3. Calibration systems, independently (`calib_check.py`, `origin_check.py`, `roots.py`)

**Systems.** `origin_check.py` (log `logs/origin_check.log`, [X]) retypes the formulas of
`one_more/order16_30b/kindA.sing.py` and `kindB.py`. The calibration equations of I alpha are exactly the three
third differences divided by 120u, 360u^2 and 5040u^3. The extras q3^2-3q2q4, q2 and q4 are the originals
divided by 7200u^2, 60u and 120u. For kind B, the cubic c is 1680 I3_s(g)/s^4 (recomputed from the triple
integral), cubic_s = dc/ds, and w9main is the factor printed in `order16_30b/logs/kindB.log`. I did not retype
the change of unknowns of II alpha (b = q(a,u) + (a-1) beta).

**Method.** My code is separate from the notes' scripts:

- (a) the degree in (P^1)^n from the diagonal Hilbert function h(t) of the multihomogenized ideal. This is a
  Macaulay-matrix rank over F_p (flint `nmod_mat`) and over Q (`fmpz_mat`), t = 1..12. It is a different method
  from the notes' charts.
- (b) the chart degrees over Q and modulo p, with my own Singular input and my own saturation loop.
- (c) exact solution over Q: the affine vdim and the vdim of the radical, a lex basis with univariate eliminant,
  and for each extra condition the ideal + extra over Q.
- (d) local multiplicities over Q at the origin of every chart, in the local ordering ds.

Logs: `logs/calib_*.log`.

| system | h(t), t = 1..12, mod 536870909 and over Q | charts: affine + at infinity | over Q: zeros | extras over Q | notes say |
|---|---|---|---|---|---|
| kind B br. 1 | 4,7,7,5,5,... (same over Q and mod 32003) | 4 + 1 at (k,s) = (inf,inf), local multiplicity 1 over Q | vdim 4, radical; eliminant 8s^4-48s^3+109s^2-105s+35 (irreducible, 2 real roots) | w9main, k, k-1, s: each gives <1> | 5 = 4 + 1, mult. 1, w9main excludes 0 on all 4 |
| kind B br. 2 | 4,9,11,11,9,9,... | 9 + 0 | vdim 9, radical | w8main, k, s: the ideal becomes <k, s> (only the point (0,0)); k-1: <1> | 9 all affine; w8main nonzero on 8 boxes, 9th box = (0,0) |
| kind A I alpha | 8,27,27,6,3,3,... | 3 + 0 | vdim 3, radical; E3 = 30u^3-36u^2+12u-1 irreducible, 3 real roots | q3^2-3q2q4, q2, q4, u: each gives <1> | 3 all affine; all three exclude 0 |
| kind A II alpha | 4,9,13,15,15,... | 12 + 3 at u = inf, all at (beta, a, 1/u) = (0,0,0), local multiplicity 3 over Q | vdim 12, radical; eliminant of degree 12 in u | q3^2-3q2q4, q2, q4, a(a-1)u: each gives <1> | 15 = 12 + 3, mult. 3 at (0,0,0), exclusion on all 12 |

In every row the degree modulo p equals the degree over Q. The numbers of solutions, the points at infinity, the
multiplicities and the exclusions agree with the notes. The exclusions hold exactly over Q (unit ideals), which is
stronger than the box enclosures. The numerical zeros (`logs/roots.log`, [N]) are 2 real and 2 complex for kind B
branch 1, matching `certified_numerics/logs/calibB_and_loc.log`. Cost of all of Section 3: under 1 min of CPU on
one core, peak 0.46 GB.

## 4. Branch 1 of order 14 with 24 stages: is this route cheaper? I agree that it is not.

**Exact check of obstruction (ii) [X]** (`lines_check.py`, log `logs/lines_check.log`; the notes have it [M]).
All five generators W, Ds, Es, Xr, V vanish identically in X at (b,c,Y) = (5,1,1) and (6,1,1). On Y = c, the
common zeros (b,c) of all X-coefficients of the five generators are exactly these two: the lex basis is
{(b-5)(b-6), (b-6)(c-1), (c-1)^2}. I did not check the parts c = 0 and Y = 0. So every square subsystem contains
these two lines in characteristic 0, and the closure is not finite without a blow-up.

**Reasons:**

1. **The method needs regular zeros or exactly known multiple ones.** The admissible points on four orbits are
   multiple modulo p (b = 5, 6, e3, e10; 17 points, multiplicities 6, 2, 4, 2 [Q, M]). Krawczyk cannot certify
   them, so Corollary 3' would need their exact coordinates over number fields of degree up to 10, and exact
   local multiplicities in a closed formulation. That is exact algebra of the same kind as the exact route.
   Moreover the multiplicities are known only modulo p.
2. **No closed formulation exists yet** (confirmed exactly above). Each blow-up chart must be checked again
   modulo p for new components, and the affine chart of the blow-up did not finish. The (P^1)^4 count needs 16
   chart bases of a system with total degrees up to 83.
3. **The count includes more than the admissible points.** It counts every zero of the square system: 652 points
   after saturation versus 252 admissible, plus the blow-up's exceptional zeros. Every spurious multiple zero
   also needs an exact multiplicity. The homotopy so far found 14 of 97 b-values and 130 certified points.
4. **The rest is done already, or is running.** The exclusion of the 7 orbits is already exact [Q, X in
   order14_24_branches]. Completeness is the only open part, and an exact Groebner-basis verification over Q is
   already running.

The numerical route fits systems like the calibration ones: square, closed after small exact changes, and with
only regular admissible zeros. Branch 1 meets none of these conditions.

## 5. Remarks (no correction needed)

1. In the Summary and Section 1 the notes say that the modular saturation degree is a bound "for all but finitely
   many p". That is right, but no computable list of the bad primes is given. Example S1 shows that a bad prime can
   give a plausible, nonzero, too-small count, so agreement across many primes remains [M] (Section 2.1).
2. The [C0-p] label of the abandoned order-14 route (`order14_proof6` to `order14_proof12`) is an instance of
   Corollary 2 with D = 0. It is valid only for systems without saturation or Rabinowitsch variables (Section 2.2).
   I sampled the programs, but did not audit them all.

## 6. Files (this folder) and how to run

Workstation folder `~/rk_chk_cn_b` (core 32, `ulimit -v` 8 GB, detached). Singular 4.4.1
(`~/rk_proofcheck/sing/bin/Singular`); Python with sympy 1.14 and python-flint 0.9.0 (`~/rk_o14branches/venv`).

- `run_all.sh`, `run2.sh`: the runs (one core, capped).
- `lemma1_random.sing`: random tests of Lemma 1 and Corollary 2.
- `sat_warning.sing`: examples S1-S3 and the controls.
- `origin_check.py`: the calibration systems compared with `order16_30b`.
- `calib_check.py SYS PRIME TMAX SINGULAR`: diagonal Hilbert function, charts over Q and modulo p, exact
  solution, extras, local multiplicities. It writes `SYS.check.sing`; the copy for kind B branch 1 is from the
  32003 run.
- `roots.py`: numerical values [N].
- `lines_check.py`: the two X-lines, exact.
- `data/`: copies of `certified_numerics/calib/*.sys`, with the kind A file split in two, and of
  `certified_numerics/data/b1_polys.txt`.
- `logs/`: all outputs, and `*.time` (GNU time: wall clock and peak memory).

Total cost: about 2 min of CPU on one core, peak 0.46 GB. No job of mine is running.
