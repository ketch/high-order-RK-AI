# Certified numerics for finite exclusion steps (idea 1 of `../strategy_review/NEW_APPROACHES.md`)

Started 2026-12-11. Research agent for the realization supervisor. Not checked by anyone else.
Labels: [P] proved here by hand; [X] exact over Q; [M] modulo a prime; [N] numerical (floating point,
not certified); [NC] certified numerics (interval/ball arithmetic, rigorous given correct software);
[Q] quoted (file and section); [H] heuristic.

Work folders: this folder (notes, scripts, small data, copied logs); workstation `~/rk_certnum/`
(cores 10-17, jobs in `~/rk_certnum/pids.txt`, own Julia depot `~/rk_certnum/depot`).
Since the laptop runs on battery (supervisor's message, 2026-12-11), every computation runs on the
workstation; this file is updated as the work proceeds.

**Checked 2026-12-11** by two independent checkers: `../checks/certified_numerics_b/CHECK.md` ("holds",
no corrections) and `../checks/certified_numerics_a/CHECK.md` ("holds with corrections"; its five corrections
are applied below: Rabinowitsch item of Section 1, Corollary 3', the II alpha multiplicity log, the
overlap handling in `scripts/solve_cert.jl`, Section 8).

## Summary

1. **Step 3, the degree bound [P].** Lemma 1: for homogeneous F_i with integer coefficients, the Hilbert
   function over Q is at most the Hilbert function over F_p, in every degree and for every prime p (no
   "lucky prime" condition). Corollary 2: if the closure of the system modulo p (in P^n, or in a product
   of projective spaces such as (P^1)^n) is finite of degree D, then the zeros over C, at infinity
   included, number at most D with multiplicity. Corollary 3/3': D certified distinct zeros (plus
   exactly known points with exactly computed multiplicities) prove completeness. What does *not* give a
   bound: the affine degree modulo p (zeros can go to infinity), and the degree of a saturation computed
   modulo p (zeros with m != 0 can reduce to m = 0); counterexamples in Section 1, tests in Section 2.
   Requirements on the formulation: square, closed (finite closure modulo p), all zeros regular or
   exactly known.
2. **Calibration (Section 3).** Order 16 with 30, kind B (both branches) and kind A (states I alpha and
   II alpha) reproduced: complete certified zero sets, and the exclusion holds on every box. Kind A I beta
   and II beta not reproduced: no closed formulation found (two attempts each). Cost: under 1 s for the
   modular degrees, about 70 s per system for homotopy and certification (45 s of it Julia compilation),
   peak 1.5 GB; plus one exact local multiplicity over Q in two cases.
3. **Branch 1 of order 14 with 24 (Section 4): not done.** Two obstructions found [M]: (i) the
   admissible points are not all regular: I_sat has 221 distinct points for degree 252; the orbits b = 5,
   b = 6 and (by degree) e3, e10 consist of multiple points (multiplicities 2, 6, 4, 2); (ii) the
   unsaturated system contains the two lines {(b,c,Y) = (5,1,1)} x X and {(6,1,1)} x X, so no square
   subsystem of the given generators has a finite closure; a blow-up along them is exact and cheap but
   did not give a verified closed formulation in the time available. A homotopy survey of the square
   subsystem (W, Ds, Xr, V) (6678 paths, 10 min) certified at least 130 distinct zeros and found 14 of the 97
   b-values, all consistent with e(b) = 0 [N]; it is far from complete.
4. **B-B (Section 5): an estimate only.** The numerical steps are cheap; the formulation (closedness)
   and the modular degree count are the bottleneck, as for branch 1.

## 0. Notation

- f = (f_1, ..., f_r), polynomials in Z[x_1, ..., x_n] (any system over Q, scaled to integer
  coefficients). V_C(f) = its common zeros in C^n.
- For a homogeneous ideal J in K[x_0, ..., x_n] (K a field): H_J(d) = dim_K (K[x]/J)_d, the Hilbert
  function; X(J) = Proj K[x]/J, the projective scheme.
- Homogenization: F_i = x_0^{deg f_i} f_i(x/x_0), with deg f_i the degree **over Q** (homogenize first,
  reduce modulo p afterwards; if the top form of f_i vanishes modulo p, then x_0 divides F_i mod p).
- X_0 = projective scheme of <F_1, ..., F_r> over Q (points taken over C); X_p = the same for the
  reductions F_i mod p over F_p (points over the algebraic closure of F_p).
- mu(P) = multiplicity of a point P of a finite scheme = length of its local ring (over the algebraic
  closure); deg X = sum of mu(P) over the points of a finite scheme X (= its constant Hilbert polynomial).
- m: a product of polynomials that is nonzero at every point that matters ("admissible" points);
  saturation = removal of the points with m = 0.

## 1. Step 3: when does a degree modulo p bound the number of solutions in characteristic 0

### Lemma 1 [P] (Hilbert functions can only drop from F_p to Q)
Let F_1, ..., F_r in Z[x_0, ..., x_n] be homogeneous (standard grading), J_Q and J_p the ideals they
generate in Q[x] and F_p[x]. Then for every degree d,

    H_{J_Q}(d) <= H_{J_p}(d).

*Proof.* Let S = Z[x_0..x_n] and J = <F_1..F_r> in S. The degree-d piece M = (S/J)_d = S_d / J_d is a
finitely generated Z-module (S_d is free of finite rank). Tensoring with Q is exact, so
M (x) Q = Q[x]_d / (J (x) Q)_d = (Q[x]/J_Q)_d. Tensoring with F_p is right exact, so
M (x) F_p = F_p[x]_d / image(J_d); and image(J_d) = sum_i image(S_{d - deg F_i}) F_i mod p =
(J_p)_d. By the structure theorem M = Z^a (+) T with T finite, so dim_Q M (x) Q = a and
dim_{F_p} M (x) F_p = a + (number of cyclic summands of T of order divisible by p) >= a. QED.

### Corollary 2 [P] (degree bound)
If X_p is finite (possibly empty), then X_0 is finite and

    sum over P in X_0(C) of mu(P)  <=  deg X_p.

*Proof.* For d large, H_{J_p}(d) equals the Hilbert polynomial of X_p, the constant deg X_p
(standard: Hartshorne, Algebraic Geometry, I.7; Hilbert functions do not change under extension of
the field, so deg X_p may be computed over F_p and counted over its closure). By Lemma 1,
H_{J_Q}(d) <= deg X_p for all large d, so the Hilbert polynomial of X_0 is bounded, hence a constant
c <= deg X_p; then dim X_0 <= 0 and deg X_0 = c, which is the sum of the local lengths over C. QED.

*Affine systems.* The affine zeros of f in C^n, with their multiplicities, are the points of X_0 in the
chart x_0 != 0, with the same local rings (dehomogenization). So the number of zeros of f in C^n,
counted with multiplicity, is at most deg X_p, **provided the homogenized system has finitely many
zeros modulo p, including the zeros at infinity** (x_0 = 0). If X_p is finite and has no points at
infinity, deg X_p equals the affine degree dim F_p[x]/<f mod p>.

### Corollary 3 [P] (completeness criterion)
Assume X_p is finite of degree D. If D pairwise distinct points of X_0 are exhibited (for instance D
pairwise disjoint complex boxes, each certified to contain a zero of the system), then X_0 consists of
exactly these points, each of multiplicity 1, and there is no other zero, finite or at infinity.

*Proof.* Each of the D points has mu >= 1 and the sum of all mu is at most D. QED.

**What the criterion needs from the formulation.**
1. *A zero of every equation.* A Krawczyk certificate for a square subsystem proves a zero of that
   subsystem only. So either the system is square (n equations in n unknowns), or the count is made
   for a square system G whose zero set contains the admissible points (a *superset formulation*);
   zeros of G that are not zeros of f are harmless extra candidates for step 4.
2. *Every zero must be regular*, otherwise it cannot be certified as an isolated zero and the count
   cannot reach D. In particular the formulation must not contain the degenerate points (m = 0) as
   multiple points.
3. *No positive-dimensional part modulo p, at infinity included.* This is checked modulo p
   (Groebner basis of the homogenized ideal; Krull dimension of the cone <= 1).
4. Nothing about "good" or "lucky" primes is needed: Lemma 1 holds for every p. An unlucky prime can
   only make the bound weaker (D larger, or X_p infinite), never wrong.

### What does NOT give a bound (counterexamples, [P])
- *Affine degree without the points at infinity.* f = p x - 1 over Q has one zero, x = 1/p; modulo p
  the affine system is {-1 = 0}, degree 0 < 1. (Projectively: F = p x - x_0, X_p = {(0:1)}, degree 1:
  the zero went to infinity, and Corollary 2 counts it there.)
- *Saturation computed modulo p.* f = x(x - p), m = x: over Q one admissible zero, x = p; modulo p,
  f = x^2 and the saturation by x is the unit ideal: degree 0 < 1. Lemma 1 does not apply because the
  saturated ideal modulo p is not generated by reductions of generators of the saturated ideal over Q.
  So "the degree of I : m^infinity modulo p" (the number used in `../one_more/order14_24_branches/`)
  is **not** an upper bound in characteristic 0 by itself; it is one for all but finitely many p
  (generic flatness), but which p are bad is not known in advance.
- *Rabinowitsch variable* (corrected after checker A). Add T m - 1 (T new) and homogenize in P^(n+1) with
  x_0. If every f_i and m has positive degree, the point (x_0, x, T) = (0, 0, 1) is always a zero of the
  homogenized system [P] (at x_0 = 0 the equations become f_i,top(x) = 0 and T m_top(x) = 0, both true at
  x = 0). It lies at infinity, so Krawczyk in the affine chart cannot certify it, and it takes up part of
  the degree. So Corollary 3 can never close the count for such a formulation; only Corollary 3', with
  the exact local multiplicity of that point, could. X_p itself is **not** infinite in general: it is
  infinite only when f has zeros at infinity at which m_top also vanishes (checker A's statement; I
  did not prove it). Checker A's tests modulo
  536870909 (`../checks/certified_numerics_a/CHECK.md`, Section 3; script `ce.sing`, log `logs/job2.log`
  there): f = x - 2, m = x: X_p finite, degree 2 (the affine zero and (x:T:h) = (0:1:0), local length 1);
  f = (x^2+y^2-5, xy-2), m = x - y: finite, degree 8 (4 affine); f = (xy-1, x-2), m = y: finite, degree 4;
  f = (xy-1, x-2), m = x: a curve at infinity. The conclusion stands: nonvanishing conditions have to be
  built into the formulation in another way (Section 4).

(Tests of the first two statements on small examples: Section 2 (t2, t3). The Rabinowitsch item is not
among the tests of Section 2; its tests are checker A's, quoted above.)

*Multiprojective version [P].* Lemma 1 and Corollaries 2, 3 hold with (P^1)^n (each unknown homogenized
separately, with its own degree over Q) or any product of projective spaces: apply Lemma 1 to the
diagonal pieces S_(t,...,t) (finitely generated Z-modules); the diagonal subring is the coordinate ring
of the Segre embedding, so for t large dim (K[x]/J)_(t,...,t) is the degree of the (finite) subscheme of
the Segre image, which has the same points and local rings. This matters in practice: a system can be
finite in (P^1)^n but not in P^n (kind A, state I alpha below).
*How deg X_p is computed in (P^1)^n* (`scripts/degmulti.py`): for each subset T of the unknowns, the chart
C_T in which x_i, i in T, is replaced by 1/x_i (exponent e -> d_i - e); X_p is finite iff every chart
ideal is zero-dimensional, and then deg X_p = sum over T of [vdim(I_T) - vdim(I_T : <x_i, i in T>^inf)]
(the points with exactly the unknowns of T at infinity). 2^n Groebner bases modulo p.

### Corollary 3' [P] (exactly known multiple points)
Assume X_p is finite of degree D. If N pairwise distinct certified regular zeros are exhibited, together
with points P_1, ..., P_k of X_0 known exactly (for instance rational points), each lying outside all
certified boxes (or in a chart that the boxes do not meet, e.g. at infinity of the affine chart of the
boxes), whose local multiplicities mu(P_j) are computed exactly, and N + sum mu(P_j) = D, then X_0
consists of exactly these points. Here mu(P_j) is the multiplicity at one geometric point (over C). For
a point P defined over a number field of degree e, all e conjugates of P are points of X_0 with the same
multiplicity, and the computation over the field gives dim_Q of the local ring at the closed point, which
is e mu(P) when the e conjugates are distinct; the sum in the count must then contain e mu(P), not mu(P),
for the whole Galois orbit (and the orbit must be disjoint from the boxes). (Same proof. The local multiplicity at a rational point is a local
computation over Q: translate the point to the origin and compute a standard basis in a local ordering,
Singular `ds`; it is small when the point is simple.)

## 2. Tests of Section 1 on small systems with known answers

Programs: `scripts/degmodp.py` (homogenize over Q, reduce modulo p, Singular: dimension of the cone, deg
X_p, zeros at infinity, affine degree), `scripts/solve_cert.jl` with `scripts/certlib.jl` (steps 1, 2, 4:
HomotopyContinuation.jl 2.24.1 for approximate zeros; Newton in 256-bit BigFloat on the exact system;
complex Krawczyk test in Arb ball arithmetic (Arblib.jl) with the exact integer coefficients; pairwise
disjointness of the boxes; enclosures of extra polynomials on the boxes). HC's own `certify` is printed
as a cross-check only (it works with the coefficients of HC's `System`, which I did not check for
exactness). Test systems in `tests/`, log `logs/tests3.log` (`tests/run_tests.sh`). Each Julia run
needs about 26 s, almost all of it compilation.

| test | system | Q (known) | modulo p | certified | conclusion |
|---|---|---|---|---|---|
| t1 | x^2+y^2-5, xy-2 | 4 regular zeros | deg X_p = 4 at p = 3, 7, 1073741789, no zeros at infinity | 4 disjoint boxes | complete (Cor. 3) [NC]+[M] |
| t2 | 7xy-1, x-y | 2 zeros (x = y = +-1/sqrt 7) | p = 7: affine degree 0 but deg X_7 = 2 (both zeros went to infinity); p = 3: 2 | 2 | complete with deg X_p (any p); the affine degree modulo 7 would wrongly say 0 |
| t3 | x(x-7), saturated by x | 1 (x = 7) | saturation modulo 7: degree 0 | - | modular saturation is no bound (Section 1) |
| t4 | x^2+y^2-5, 3xy-6 | 4 | p = 3: X_3 infinite (cone dimension 2): no conclusion; p = 7: 4 | 4 | an unlucky prime only weakens; p = 7 gives completeness |
| t5 | (x-1)^2, y-x | 1 double zero | deg X_p = 2 | 0 (Krawczyk cannot certify a double zero; Newton matrix singular) | inconclusive, correctly |
| t6 | xy-1, xy+x-2 | 1 affine zero + 3 at infinity (with multiplicity) | deg X_p = 4, cone at infinity of dimension 1 | 1 | inconclusive: the 3 points at infinity would have to be certified in other charts |

## 3. Calibration: kinds A and B of `../one_more/order16_30b/NOTES.md` (order 16 with 30 stages)

[Q] `order16_30b/NOTES.md` Section 3: for the states I alpha, II alpha, I beta the equations "N9 in
<I_2, I_3, I_4>" (three third differences of the moments Q_j = P(j) u^j m_j, j = 1..6, unknowns b, a, u;
u = 1/x) have 3, 12, 12 solutions after saturation (Singular over Q), and adding q3^2 = 3 q2 q4, or q2 = 0,
or q4 = 0 gives the unit ideal; II beta was done with resultants. Admissible: u a (a-1) (b in II beta)
nonzero, and the moment vector nonzero.

**Step 0, the formulation (the main work).** The systems as written (`scripts/kindA_sys.py`) do not
satisfy Corollary 2: modulo p, I alpha has a curve at infinity in P^3 (but is finite in (P^1)^3, degree
3); II alpha has the affine curve {a = 1, b = q(a,u)}; I beta the plane a = 0; II beta four planes and
four lines (`logs/kindA2_degmulti.log`; components from `scripts/components.py`). These are removed by
exact operations over Q that are valid at admissible points (`scripts/kindA_sys2.py`, all checked by
exact polynomial division in sympy):
1. the moments are a functional up to scale, so all Q_j are divided by their gcd G over Q[b,a,u]
   (G = 120 u; 120 a u for I beta; 120 b u (a-1)(a-b)(b-1) for II beta: where G = 0 all moments vanish,
   which is not admissible);
2. each equation is divided by the largest power of each factor of the nonzero product of the state;
3. II alpha: the change of unknowns b = q(a,u) + (a-1) beta, q read off from the component modulo p (any
   polynomial q gives a valid change of unknowns where a != 1), then division by powers of a-1. The first
   equation becomes beta = 0.
4. I beta: v = a u (u = v/a); this moves the bad curve from u = infinity to (a, v) = (infinity, infinity),
   but does not remove it. Not pursued further, nor II beta (four lines over special (a, b) remain; they
   would need blow-ups at those points).

**Results** (modulo 536870909 [M] for the degree; certification [NC]; `logs/calibA.log`,
`logs/kindA2_degmulti.log`; systems in `calib/kindA2_Ia_IIa_systems.txt`):

| state | deg X_p in (P^1)^3 | certified regular zeros | exactly known points | complete? | exclusion |
|---|---|---|---|---|---|
| I alpha | 3 (all affine) | 3, disjoint boxes | - | yes (Cor. 3) | at all 3 boxes q3^2 - 3 q2 q4, q2, q4 exclude 0 |
| II alpha | 15 (12 affine, 3 at u = infinity) | 12 (affine chart; the same 12 in the chart u -> 1/u) | (beta, a, 1/u) = (0, 0, 0), local multiplicity 3 over Q [X] (Singular, ordering ds; my run was not logged, see below) | yes (Cor. 3') | at all 12 boxes the three conditions exclude 0 |
| I beta | X_p infinite | - | - | no conclusion | - |
| II beta | X_p infinite | - | - | no conclusion | - |

*Log of the II alpha multiplicity.* My computation (`scripts/chart_sing.py calib/kindA2_IIa.sys ... u`
with `scripts/tail_IIa_inf.sing` and `tail_IIa_loc.sing`) printed "local multiplicity at the origin over Q: 3"
to the terminal only; no log file was written. Checker A reproduced it with the same scripts:
`../checks/certified_numerics_a/logs/job1.log`, line 129 ("local multiplicity at the origin over Q: 3");
line 139 there is the kind B branch-1 value 1.

So for I alpha and II alpha the known result (no kind A end) is reproduced without a Groebner basis over
Q: [P] Lemma 1 + [M] one modular degree + [NC] Krawczyk + (II alpha) one exact local multiplicity at
a rational point. The point at infinity of II alpha has a = 0, which is not admissible anyway.
Also, the exclusion argument needs: if q4 != 0 then q3^2 = 3 q2 q4 (NOTES of order16_30b, Section 3); the
three quantities are homogeneous in the moments, so dividing the moments by G does not matter.

**Kind B** ([Q] `order16_30b/NOTES.md` Section 4, `kindB.py`: c(s,k) = 8s^3-(21+14k)s^2+(14+42k)s-35k;
branch 1: c = c_s = 0 and the main factor of w9 must vanish, excluded there by a resultant
2^12 5^3 7^6 23 59 1933; branch 2: c = 0 and the main factors of w8 and w9 must both vanish; admissible:
k != 0, 1, s != 0). Systems `calib/kindB_br1.sys` (square system c, c_s; extras w9main, k, k-1, s) and
`calib/kindB_br2.sys` (c, w9main; extras w8main, k, k-1, s); `scripts/runB.sh`, log
`logs/calibB_and_loc.log`.

| branch | deg X_p in (P^1)^2 (two primes) | certified | exactly known | complete? | exclusion |
|---|---|---|---|---|---|
| 1 | 5 (4 affine, 1 at (k,s) = (inf,inf)) | 4 | (1/k, 1/s) = (0,0), local multiplicity 1 over Q [X] | yes (Cor. 3') | w9main excludes 0 on all 4 boxes; the point at infinity is not admissible |
| 2 | 9 (all affine) | 9 | - | yes (Cor. 3) | w8main excludes 0 on 8 boxes; the 9th box has center exactly (0,0), an exact zero of the system, so its unique zero is k = s = 0, not admissible |

So kinds B (both branches) and A (I alpha, II alpha) are reproduced; kind A I beta and II beta are not,
because no closed formulation was found in the time spent (two attempts each).

**Cost.** Per state: modular degree in (P^1)^3, 8 Groebner bases, under 1 s; homotopy (polyhedral start
system, 3 resp. 15 paths) and certification about 70 s wall clock, of which about 45 s is Julia
compilation; peak memory 1.36 GB (Julia). The formulation (steps 1-4) took most of the working time.

## 4. Branch 1 of order 14 with 24 stages

[Q] System of `../one_more/order14_24_branches/NOTES.md` (branch 1): unknowns X, Y, c, b; generators W
(= P21(b,c)), Ds = D(Y), Es = E(Y), Xr = D_Y(X), V = Delta (file `data/b1_polys.txt`, copied); admissible
points have m = c Y (Y-c) lc_Y(D) != 0 (`data/lcD.txt`). I_sat = I : m^inf has degree 252 modulo
primes [M], b-eliminant e(b) of degree 97 (`data/b1_e.txt`), factors of degrees 1, 1, 3, 10, 12, 22, 48 [X] [Q].

### 4.1 Structure of I_sat modulo 536870909 [M] (`scripts/tailB.sing`, `tailC.sing`, `tailE.sing`; log `logs/b1_Isat_structure_536870909.log`)

- I_sat is **not radical**: 252 points with multiplicity, **221 distinct** (primary decomposition,
  `primdecGTZ`). Univariate eliminants: X degree 161 (squarefree part 149), Y 158 (140), c 117 (97),
  b 97 (97). 
- The non-reduced points (17 distinct, total multiplicity 48):

| primary component | points | multiplicity each | b | what vanishes there |
|---|---|---|---|---|
| 4 | 2 | 6 | b = 6 | X = Y, D'(Y) = 0 (Y a double root of D), dXr/dX = dV/dX = 0; Jacobian of the five generators of rank <= 2 |
| 5 | 2 | 2 | b = 5 | X = Y, D'(Y) = 0; Jacobian rank 3 |
| 7 | 3 | 4 | cubic in b (the orbit e3, by degree) | dXr/dX = dV/dX = 0 (X a double root of D_Y); rank <= 2 |
| 11 | 10 | 2 | degree 10 (the orbit e10, by degree) | none of the tested special conditions; rank 3 |

  The other 204 points (the orbits e12, e22, e48 and the rest of the 1-, 3-, 10-orbits' fibres) are
  reduced. So **the points of the orbits b = 5, b = 6, e3, e10 are multiple zeros of every formulation
  containing these generators** (if the multiplicity is the same in characteristic 0, which is the generic
  situation but is not proved). Krawczyk cannot certify them (step 2 fails at multiple zeros). Two ways
  around it: (i) exact local multiplicities at these 17 points (Corollary 3'), which needs their exact
  coordinates: over b = 5 and b = 6 there are two points each (a prime of degree 2 with b rational, so
  presumably a quadratic field), and on components 7 and 11 the prime has the same degree as its
  b-eliminant (3 and 10), so b separates the points and X, Y, c are polynomials in b modulo p; if the
  same holds over Q, each local computation is over a number field of degree at most 10; (ii) deflation
  (adding the Jacobian rank conditions), which gives only weak lower bounds for multiplicities 4 and 6.

### 4.2 Square formulations

Corollary 2 needs a square system whose zero set, closed in (P^1)^4 or P^4, is finite modulo p. Square
subsystems of the five generators, affine, modulo 536870909 (`scripts/tailF.sing`, `tailD.sing`):
- (Ds, Es, Xr, V) (W dropped): dimension 1, and still dimension 1 after saturation by m. Adding W back
  gives the 372 points of `J : m^inf + W` (an overdetermined system). So dropping W leaves a curve
  of zeros with m != 0: **not closed**.
- (W, Ds, Es, Xr): dimension 1 (X only in Xr), as expected.
- (W, Ds, Xr, V) (Es dropped): dimension 1 (it contains the lines below); after saturation by m it is
  finite of degree 652 (`logs/F3_p1.log`, 1419 s). So its only obstruction to closedness in the affine
  chart is in m = 0; closedness at infinity was not reached (below).
- The unsaturated ideal I of all five generators has dimension 1 (`scripts/tailG.sing`, log
  `logs/G_p1.log`): its positive-dimensional part with c Y (Y-c) = 0 consists of the two **lines
  {(b, c, Y) = (5, 1, 1), X arbitrary} and {(b, c, Y) = (6, 1, 1), X arbitrary}** (in Y = c; nothing in
  c = 0 or Y = 0) [M]; the positive-dimensional part in lc_Y(D) = 0 is the same two lines. Every square subsystem
  contains these lines, so **no square subsystem of the given generators is closed**, in any
  compactification. They have to be removed first, e.g. by a blow-up along each line (new unknowns
  w = Y - c != 0, c = 1 + w gamma, b = 5 + w beta, then division by powers of w; and the same at b = 6),
  which is exact and cheap, but each blow-up chart has to be checked again for new components (at
  infinity in the new unknowns, as happened in kind A, I beta).
- Checker B confirmed this in characteristic 0 [X] (`../checks/certified_numerics_b/CHECK.md`,
  `lines_check.py`, log `logs/lines_check.log` there): all five generators W, Ds, Es, Xr, V vanish
  identically in X at (b,c,Y) = (5,1,1) and (6,1,1), and on Y = c these are the only common zeros of all
  X-coefficients (lex basis {(b-5)(b-6), (b-6)(c-1), (c-1)^2}); the parts c = 0 and Y = 0 were not checked
  there.
- The admissible orbits b = 5 and b = 6 are exactly the ones over which these degenerate lines lie, and
  their admissible points are the multiple points of 4.1 (multiplicities 2 and 6).

### 4.3 Homotopy run on the square subsystem (W, Ds, Xr, V) (not closed, so a numerical survey only)

`b1/b1_WDXV.sys` (`scripts/mk_b1sys.py`), HomotopyContinuation.jl, polyhedral start system, one core
(log `logs/b1_WDXV_hc.log`): Bezout number 231,336, **6678 paths** (mixed volume), 10.4 min wall clock
(HC 398 s), peak 1.6 GB. Result: 682 finite endpoints (30 classified nonsingular, 652 "singular" by HC's
condition-number test), 1385 at infinity, the rest failed or on the positive-dimensional part (the two
X-lines). My 256-bit Newton/Krawczyk step certified **none** of the 682: the coefficients (up to 25
digits) make the Jacobian badly scaled, and the Newton stopping test (step below 2^-236 relative) was
never met. HC's own `certify` (Float64-rounded coefficients; cross-check only) reported 96 distinct
certified solution intervals. Rerun with 1024-bit arithmetic and a step test of 2^-512 (log
`logs/b1_WDXV_hc2.log`; a new random seed, so different endpoints): 523 finite endpoints, **222
certified; a pairwise disjoint subset of 130 boxes kept** (a lower bound for the number of distinct zeros:
overlapping boxes need not contain the same zero), 301 not certified; 10.5 min wall clock, peak 1.6 GB.
Per-box classification (`scripts/b1_post.jl`, 1024-bit boxes; `b1/b1_WDXV_points_classified.txt`):
- 105 boxes: Es excludes 0, so they contain no zero of the full system [NC];
- 6 boxes: Es not excluded, but Y - c (5 boxes) or lc_Y(D) (1 box) not excluded: possibly degenerate; at
  all 6, e(b) excludes 0 on the box (so if they were admissible, e would be incomplete; they are
  presumably on Y = c);
- 19 boxes ("candidates": Es not excluded, all nonvanishing factors exclude 0) with **14 distinct
  b-values**, and at each of them e(b) does not exclude 0 (consistent with e(b) = 0).
So the numerical run is consistent with the list of 97 b-values but found only 14 of them [N]: the
polyhedral homotopy on this badly scaled system (25-digit coefficients, degree 42) loses most of the
admissible points (multiple points, ill-conditioned endpoints, failed paths). As a completeness check by
itself it is worthless here; better scaling, adaptive-precision tracking, or a monodromy solve started
from the known points would be needed.

**Blow-up of the two X-lines** (`scripts/tailH.sing`, `tailI.sing`; new unknowns (X, w, g, be) with
c = 1 + w g, Y = c + w, b = 5 + w be; exact over Q). The generators are divisible by w^1, w^2, w^1, w^1,
w^1 (W, Ds, Es, Xr, V); after division their (X, w, g, be)-degrees are W (0,41,21,21), Ds (0,16,9,9), Es
(0,10,7,4), Xr (2,16,8,9), V (4,15,11,4), total degrees 83, 34, 21, 33, 32. Modulo 536870909: with W
dropped the affine chart and the chart X -> 1/X still have dimension 1 (expected: (Ds, Es, Xr, V) has a
curve with m != 0); with Es dropped the Groebner basis of the affine chart did not finish in the time I
had (see "Jobs" below). So **no closed square formulation of branch 1 was obtained.**

## 5. Outlook for the B-B systems of order 14 (step (d); not attempted) [H, my estimate]

[Q] `cgpt/order14-24/bb/README.md` and `bb/systems.json`: per end 7 unknowns (opening parameters a, b;
scale c; normalized nodes D, T; s, beta) and 6 local equations (the moment rows of the scalar identity),
so each end lies on a curve (the "source curve"); the joint conditions are 12 mutual equations
B(a,d) = B(ta,d) = B(Ja,d) = 0, plus the opposite-plane test. All seven pairs have finitely many
physical candidates [Q], none is excluded. In `../one_more/order14_24_branches/` msolve did not finish
any of the seven full systems within 25.7 GB modulo one prime [Q].

How the method would apply: unknowns of both ends (14), the 12 local equations and 2 of the joint
equations form a square system G; its zeros are the pairs (point of the left curve, point of the right
curve) meeting 2 joint conditions, a finite set if the two chosen conditions are independent on the
product of the curves; every candidate is a zero of G. The remaining 10 joint equations and the opposite
test are the "extra" polynomials of step 4: a box on which one of them excludes 0 contains no
candidate. This needs no exact equality anywhere: the exclusion only uses nonvanishing.

What it would cost, and where it can fail:
1. *Closedness (step 3) is the main obstacle*, as in branch 1 and kind A: the local systems have
   exceptional charts, pencils, zero bridge nodes and degenerate curves that ChatGPT's notes treat
   separately; each such positive-dimensional piece of the closure must be removed by exact substitution
   or division (Section 3, steps 1-4; Section 4.2) before Corollary 2 applies. On the record of this
   folder, that took most of the time even for 3-unknown systems, and failed twice for kind A I beta.
2. *The modular degree.* For (P^1)^14 the chart method needs 2^14 Groebner bases modulo p of a
   14-unknown system, each at least as hard as the systems on which msolve ran out of memory. A single
   homogenization in P^14 needs one basis but is unlikely to be finite at infinity. Better: eliminate
   inside each end first (the source curve as a plane curve in two of the unknowns, the others rational
   on it, as in the ChatGPT notes), giving 4 unknowns (two per end), 2 curve equations and 2 joint
   equations; then 16 charts of 4-unknown bases, comparable to branch 1 (seconds to minutes each).
3. *Number of paths.* The count is the intersection number of two joint conditions on the product of two
   curves: roughly (degree of the left curve) x (degree of the right curve) x (degrees of the joint
   equations); with curve degrees in the hundreds (a "degree-612 component" occurs for II-beta/II-beta
   [Q]), 10^5 to 10^7 paths per pair is plausible. HomotopyContinuation.jl tracks of the order of
   10^3-10^4 paths per core-minute for systems of this size [H: from the small runs here, not measured
   at that size]; certification cost about 0.45 s per endpoint at 1024 bits for branch 1 (4 unknowns, degrees up to 42; Section 4.3).
   So a few core-hours to a few core-days per pair, if the formulation is closed and all zeros are
   regular.
4. *Multiple zeros.* Any multiple zero (spurious or not) must be known exactly with its multiplicity
   (Corollary 3'), or the count does not close. In branch 1 the admissible points themselves are multiple
   on four orbits, so this is a real risk.

My estimate: the numerical part is cheap; the formulation work per pair is of the same size as the
existing ChatGPT case analysis, and the modular degree count is feasible only after elimination to
about 4 unknowns. I would not start B-B before branch 1 has been closed this way.

## 6. What would be needed to finish branch 1 this way

1. A closed square formulation: remove the two X-lines (blow-up, Section 4.3; check every chart of the
   closure modulo p; repeat for any new component), keeping all admissible points as zeros.
2. The 17 multiple admissible points (orbits b = 5, 6, e3, e10): exact coordinates (over Q, Q[b]/e3,
   Q[b]/e10; on these components X, Y, c are polynomials in b modulo p) and exact local multiplicities in
   the new formulation (Corollary 3'). Every *spurious* multiple zero of the square formulation needs the
   same treatment, and their number is unknown.
3. A homotopy that actually finds all regular zeros: the plain polyhedral run found 14 of 97 b-values.
   Rescaling of the unknowns and coefficients, adaptive-precision tracking, and monodromy from the
   known points are the obvious next tries.
4. Exclusion: the opening tests are rank conditions at (b, k) over the number field of each orbit [Q].
   Numerically one would certify full column rank of the same Macaulay matrices on each certified box
   (an interval determinant of a nonsingular square minor); that is not implemented. Alternatively, a
   certified box can be matched to a root of e(b) only with an exact argument (a root-separation bound
   from an arithmetic Bezout theorem, or exact algebra), because numerics cannot prove e(b) = 0 at a
   zero.
My judgment [H]: items 1-3 are each of the size of the whole calibration, and item 2 needs exact
computation over number fields of degree up to 10; for branch 1 this route is not clearly cheaper than
the exact verification already running (`b1_gb_verify3`, PID 2955461, not touched).

## 7. Costs (workstation, one core per job; peak resident memory)

| computation | wall clock | peak memory |
|---|---|---|
| install of HomotopyContinuation.jl etc. in `~/rk_certnum/depot` | 6 min | 0.7 GB |
| small tests (Section 2), per system | 30 s (26 s compilation) | 1.4 GB |
| kind A / kind B, per system: degree in (P^1)^n modulo p | < 1 s | < 0.1 GB |
| kind A / kind B, per system: homotopy + Krawczyk + extras | 66-70 s (45 s compilation) | 1.3-1.5 GB |
| branch 1: I_sat, radical by Seidenberg's lemma (`tailB`) | did not finish before I read the log (my log stops after the eliminant degrees; the 221 rests on `tailC`); checker A: 1791 s at p = 2^31-1, giving 221 | 0.15 GB |
| branch 1: primary decomposition of I_sat (`tailC`) | 131 s | < 0.3 GB |
| branch 1: (W, Ds, Xr, V) unsaturated / saturated by m (`tailF_3`) | 806 s / 1419 s | 0.4 GB |
| branch 1: homotopy on (W, Ds, Xr, V), 6678 paths | 6.7 min | 1.6 GB |
| branch 1: certification of 523 endpoints at 1024 bits | 3.9 min | (same job) |

## 8. References (details verified by checker A, `../checks/certified_numerics_a/CHECK.md`; I did not read
the papers, and nothing in Sections 1-4 depends on them)

- P. Breiding, K. Rose, S. Timme, "Certifying zeros of polynomial systems using interval arithmetic",
  ACM Trans. Math. Software 49 (1) (2023) 1-14, doi:10.1145/3580277 (the method behind
  HomotopyContinuation.jl's `certify`).
- J. D. Hauenstein, F. Sottile, "Algorithm 921: alphaCertified: certifying solutions to polynomial
  systems", ACM Trans. Math. Software 38 (4) (2012), pages 1-20 per Crossref, doi:10.1145/2331130.2331136
  (the article number, 28, is unconfirmed).
- S. M. Rump, "Verification methods: rigorous results using floating-point arithmetic", Acta Numerica 19
  (2010) 287-449, doi:10.1017/S096249291000005X (Krawczyk operator, existence and uniqueness).
- C. D'Andrea, T. Krick, M. Sombra, "Heights of varieties in multiprojective spaces and arithmetic
  Nullstellensaetze", Ann. Sci. Ec. Norm. Super. (4) 46 (2013) 549-627, doi:10.24033/asens.2196 (height
  bounds that would turn numerical closeness into equality; item 4 of Section 6).
- J. D. Hauenstein, B. Mourrain, A. Szanto, "Certifying isolated singular points and their multiplicity
  structure", Proc. ISSAC 2015, 213-220, doi:10.1145/2755996.2756645 (multiple zeros; item 2 of Section 6).
- For Lemma 1, checker B suggests E. A. Arnold, "Modular algorithms for computing Groebner bases",
  J. Symbolic Comput. 35 (2003) 403-419, as a place where the inequality "Hilbert function modulo p >=
  Hilbert function over Q" is stated. **From memory and unverified** (neither checker nor I looked it up).
The degree statement of Section 1 is proved here from the structure theorem for finitely generated
abelian groups and standard facts on Hilbert polynomials (Hartshorne, Algebraic Geometry, I.7); no
literature result is used for it.

## 9. Files

In this folder (all scripts run on the workstation in `~/rk_certnum/`, Singular
`~/rk_proofcheck/sing/bin/Singular` 4.4.1, Julia 1.10 with `~/rk_certnum/env`, Python venv of
`~/rk_o14branches/venv` for sympy):
- `NOTES.md` (this file).
- `scripts/certlib.jl` (sparse integer polynomials, Newton in BigFloat, complex Krawczyk in Arb, box
  evaluation), `scripts/solve_cert.jl` (steps 1, 2, 4; options: start system, chart, `CERT_PREC`),
  `scripts/b1_post.jl` (branch-1 box classification). After checker A (2026-12-11): `solve_cert.jl` keeps a pairwise disjoint
  subset of the certified boxes and reports its size as a lower bound (overlapping boxes need not contain
  the same zero); with `CERT_COMPLETENESS=1` it stops with an error if the kept boxes overlap. Not rerun:
  the calibration runs had no overlapping boxes (checker A), and the branch-1 run is a survey only.
- `scripts/degmodp.py` (degree in P^n modulo p), `scripts/degmulti.py` (degree in (P^1)^n modulo p by
  charts), `scripts/components.py` (minimal primes modulo p, optional chart), `scripts/chart_sing.py`
  (a chart over Q, for exact local multiplicities).
- `scripts/kindA_sys.py`, `scripts/kindA_sys2.py` (kind A systems, raw and reformulated),
  `scripts/runA.sh`, `scripts/runB.sh`, `scripts/tail_IIa_inf.sing`, `tail_IIa_loc.sing`,
  `tail_kB_loc.sing`.
- `scripts/mk_sing.py`, `scripts/tailA.sing` ... `tailI.sing`, `tailF_3/4/5.sing`, `mk_blowup.sh`,
  `mk_blowupI.sh`, `mk_b1sys.py` (branch-1 analyses), `scripts/launch.sh` (detached pinned capped job),
  `scripts/ws.sh` (ssh with retries: the workstation's ssh resets connections at key exchange from time to
  time).
- `tests/` (Section 2), `calib/` (kind A and B systems), `b1/b1_WDXV_points_classified.txt`,
  `data/` (copies of `b1_polys.txt`, `b1_e.txt`, `lcD.txt` from `../one_more/order14_24_branches/b1/`).
- `logs/`: `tests3.log`, `calibA.log`, `calibB_and_loc.log`, `kindA2_degmulti.log`,
  `b1_Isat_structure_536870909.log`, `b1_square_subsystems_and_lines.log`, `b1_WDXV_hc.log`,
  `b1_WDXV_hc2.log`, `b1_blowup_dropW_and_post.log`.
Larger outputs (certified points at 1024 bits, HC endpoints) stay on the workstation in
`~/rk_certnum/b1/` and `~/rk_certnum/calib/`.

## 10. Jobs

Still running when this was written (2026-12-11 05:47 workstation time):
- *Update 2026-12-11 (supervisor):* PID 727348 below was stopped by the supervisor at about 06:30, before it printed a result; nothing depends on it.
- **PID 727348**, core 11, cap 16 GB (resident about 1 GB), `~/rk_certnum/I_drop3.sing`, log
  `~/rk_certnum/logs/I_drop3.log`: the blown-up square system (W, Ds, Xr, V) in (X, w, g, be) modulo
  536870909: dimension of the affine chart, the part with w = 0, the saturation by w, and the positive-
  dimensional components. If "affine chart: dim 0" appears, the blow-up has removed the X-lines in the
  affine chart, and the next step is the 15 other charts of (P^1)^4 (`scripts/tailH.sing` with DROP = 3
  does all 16). If dim 1, the components printed show what remains. Stop it with `kill 727348` if the
  core is needed; nothing depends on it.
All other jobs of this work have finished or were stopped by PID (`~/rk_certnum/pids.txt`, copy in
`logs/workstation_pids.txt`). Not touched: PID 2955461 (`b1_gb_verify3`).

## Log of work
- 2026-12-11 04:35-05:45 (workstation clock): everything above. All jobs are listed in
  `~/rk_certnum/pids.txt` with start times; stops are recorded there with reasons.
