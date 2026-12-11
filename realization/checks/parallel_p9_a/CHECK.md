# Check of `realization/parallel/p9/NOTES.md` (P(9) >= 3? two processors at depth 9), checker A

Date: 2026-12-11. Independent checker A (another checker may work on the same note; no coordination). I did not edit
the note. Scope (from the brief): (1) the two reductions (R1), (R2), line by line; (2) the complex tableau
`methods/s17_p9lin_d9_w22222222_complex_k18.txt` with my own evaluator and my own Newton iteration in high precision;
(3) the step from one complex solution to "the ideal is not [1]" and the remark about primes.
Computations: laptop for quick checks (under 1 s each), workstation cores 55 and 56 (single-threaded, MemoryMax 16 GB)
for the Newton runs; logs copied to this folder. All programs here are mine; I did not run or read the author's
`check_tab.py`, `check_full.py`, `polish_cf.jl` or `screen.jl` (I read `cfree.jl` only to see its variable layout, and
used the author's c-free float64 points of two stalled real runs as negative controls).

**Labels.** [P] proved by hand here; [X] exact computation; [N] numerical (high-precision floating point; not a proof);
[Q] quoted with location; [H] heuristic.

**Notation.** As in the note: tableau A (strictly lower triangular), b, c = A1, C = diag(c); a word w is a product of the
letters A, C; Q_w = w(J,t)1 (J = integration from 0, t = multiplication by t); <f> = int_0^1 f. Linear order p = the
caterpillar conditions b w 1 = <Q_w>, |w| <= p-1. A schedule in p steps: k(i) in {0..p-1} with a_ij != 0 => k(j) < k(i);
n_k = stages on step k (`../../parallel/PREFIX_LEMMA.md`, Notation, checked three times). (*) is the c-free system of
the note: unknowns c', b', A' on stages 2..S, equations F_w := b' w(A',C') c' - <Q_{wC}> = 0 for |w| <= p-2.
"Slice": the unknowns not in a chosen pivot set are held fixed.

## Verdict

**Holds with corrections.** (R1) and (R2) are correct [P]. The complex tableau is confirmed [N]: own evaluator at 300
digits reproduces the stated defects (7.5e-82 through order 9, 1.07 at order 10, depth 9, 2 stages per level); my own
Newton iteration converges **quadratically** on all 255 equations, 8.3e-83 -> 3.3e-165 -> 3.5e-317 (320 digits) ->
2.9e-630 (650 digits), to a point 4.5e-83 from the file point; the Jacobian has rank exactly 114 of 144 (complex) at that
point (pivot 114 = 3.8e-10, pivot 115 = 1.0e-651), and solutions persist when all 30 slice coordinates are perturbed
(local dimension 30, smooth point) [N]. Negative controls (two real near-misses from the author's real depth-9 search)
stall at 5.3e-13 and 1.3e-12 under the same procedure. The algebraic consequence "the ideal of (*) is not the unit
ideal, and its reduction modulo P is not the unit ideal for all but finitely many primes" is correct [P given the
complex solution].

Corrections (one substantive, the others wording):

1. **Overstated consequence (substantive).** Summary item 2 says "no Groebner-basis computation over Q, and none modulo
   all but finitely many primes, can prove P(9) >= 3" and "Any proof must use that the tableau is real"; Section 3.1
   says "The statement P(9) >= 3, if true, is a statement about real solutions". These follow only for the
   **linear-order** system (*). P(9) is defined with *classical* order 9, and the complex tableau does not have
   classical order 9: it already fails the first non-caterpillar condition, of order 5 (b (Ac)^2 - 1/20 = -5.9e-4 + 3.5e-3 i;
   also b A (Ac)^2 - 1/120 = -5.1e-4 + 9.3e-4 i at order 6; evaluated at 90 digits) [N]. Whether the classical order-9 system with widths
   (2,...,2) has complex solutions is not known; a proof over C (or modulo primes) that uses the non-caterpillar
   conditions is not excluded by this note. Suggested wording: "no Groebner-basis computation on the caterpillar
   system (*) (over Q, or modulo all but finitely many primes) can prove P(9) >= 3; a proof must use that the tableau
   is real, or use order conditions beyond the linear ones."
2. **"Equivalently" (Section 5, first bullet).** "P(9) >= 3 (equivalently: (*) at widths 2^8 has no real solution)" is
   only an implication: no real solution of (*) => P(9) >= 3. The converse can fail, since a real solution of (*)
   has only linear order 9. The equivalence holds for the linear-order version of P (least processors for linear
   order 9 at depth 9), which is what Summary item 1 states correctly.
3. **Section 3.1, the 320-bit polish.** "a steady decrease by about 1e-16 per step ... which a point without a nearby
   solution cannot do" is a heuristic argument. It is now superseded by the quadratic convergence below; suggest
   citing it (Section 3.2 here).
4. Minor: Section 1 (R1) should say that the merge to n_0 = 1 is the normalization of `../PREFIX_LEMMA.md` (it says
   "WLOG" with a pointer to the Notation there, which is fine), and (R2) could add the one-line reason that the padded
   dummy stage contributes nothing (below). Not errors.

Recommendation: commit the note after correction 1 (and 2). The complex tableau file can be committed as it is (its
header claims are all confirmed here).

## 1. (R1) c-free form [P]

Claim: with stage 1 alone on step 0, linear order p is equivalent to b_1 = 1 - sum_{i>=2} b_i,
a_i1 = c_i - sum_{j>=2} a_ij, and (*) with c' free; 2^(p-1) - 1 equations.

Proof (my own, line by line).
(a) Words. For nonempty w, w = w'A or w = w'C. Since A1 = c = C1 (C1 = diag(c)1 = c), w1 = w'c. On the polynomial
side, Q_{w'A} = w'(J,t) J1 = w'(J,t) t and Q_{w'C} = w'(J,t) t 1 = w'(J,t) t, so both words give the same condition
b w'c = <w'(J,t) t> = <Q_{w'C}>. The empty word gives b 1 = 1. So linear order p is exactly: b1 = 1 and
b w'c = <Q_{w'C}> for |w'| <= p-2. The number of distinct conditions is 1 + sum_{k=0}^{p-2} 2^k = 2^(p-1), i.e. 256
(the "256 caterpillar conditions" of the file header) and 255 without b1 = 1.
(b) Stage 1 drops out. Stage 1 has a zero row (step 0), so c_1 = 0; for every word w'', (A x)_1 = 0 and
(C x)_1 = c_1 x_1 = 0, so (w''c)_1 = 0 (also for w'' empty). Hence b w'c = sum_{i>=2} b_i (w'c)_i, and for i >= 2,
(A x)_i = a_i1 x_1 + sum_{j>=2} a_ij x_j = sum_{j>=2} a_ij x_j whenever x_1 = 0. By induction on |w'|, the restriction
of w'c to stages 2..S is w'(A',C')c', where A', C' are the restrictions. Column 1 of A appears only in c_i = sum_j a_ij.
(c) The map (A, b) -> (A', c', b') is a bijection between tableaux (with stage 1 on step 0) and points of
(A', c', b'), with inverse a_i1 = c_i - sum_{j>=2} a_ij; b_1 is determined by b1 = 1. Both directions are polynomial
(affine linear in the changed coordinates), real points correspond to real points, complex to complex. The inverse
keeps the schedule: a_i1 may be nonzero for every i >= 2, which is allowed since k(1) = 0 < k(i).
So linear order p <=> (*) with these formulas. This uses only A1 = c = C1 and the zero row of stage 1; nothing about
the non-caterpillar order conditions enters, so the elimination is exact for linear order. QED.

Numerical confirmation [N]: rebuilding the full 17-stage tableau from my refined c-free point (650 digits) with these
two formulas (`refined_to_tab.py`) and evaluating all 511 words of the original form b w 1 (`check_tab_a.py`) gives
max relative defect 5.1e-637 (limited by the 640 digits written), `check_refined_full_650.txt`.

## 2. (R2) one schedule suffices [P]

Claim: every method with a schedule in 9 steps with n_k <= 2 gives a real solution of (*) for widths (2,...,2), with
a_ij free whenever step(j) < step(i).

Proof. Merge step-0 stages into stage 1 (`../../parallel/PREFIX_LEMMA.md`, Notation: changes no elementary weight,
keeps the schedule, n_0 = 1; checked in `../parallel_prefix_a/CHECK.md` and `../parallel_prefix_b/CHECK.md`).
Order the stages by step (a permutation similarity keeps A strictly lower triangular because a_ij != 0 => k(j) < k(i)).
For each step k = 1..8 with n_k < 2 (n_k = 0 is allowed too) add 2 - n_k dummy stages on step k with zero row, zero
column and zero weight. A dummy stage d has c_d = 0, so (C x)_d = 0 and (A x)_d = 0 for every x, hence (w c)_d = 0 for
every word; its zero column means it never enters another stage's value, and b_d = 0. So every b w 1 is unchanged,
and the padded tableau is a real point of the widths-(2,...,2) system in which the entries not present are zeros (the
system has them as free unknowns, which zero is allowed to be). The schedule system is defined by steps, not by
levels (longest chains), so methods whose level widths exceed 2 but which have *some* 2-processor schedule are
covered too. Classical order 9 implies linear order 9 (the caterpillar trees are among the trees), so emptiness of the
real solution set of (*) at widths (2,...,2) implies P(9) >= 3. QED.

Counts: 16 nodes + 16 weights + 4 x C(8,2) = 112 entries = 144 unknowns; 255 equations of degree <= 9 (|w'| <= 7
letters, plus b' and c'). Confirmed by my code (`newton_a.py` builds the pattern level(j) < level(i) from the file and
finds 112 positions, all nonzero in the file).
Side claim "Of the 256 width profiles the prefix lemma leaves 210 (48, 69, 56, 28, 8, 1 with 11..16 stages besides
stage 1)": confirmed [X] by enumeration of n_k in {1,2} with s_m = 1 + n_1 + ... + n_m >= 4, 6, 7, 9, 10, 12 for
m = 3..8 (PREFIX_LEMMA Theorem 2 bounds for q = m+1); my counts: (11:48, 12:69, 13:56, 14:28, 15:8, 16:1), total 210.

## 3. The complex tableau [N]

### 3.1 Own evaluator (`check_tab_a.py`, mpmath, 300 digits)

Reads only the tableau file; builds all words |w| <= 9 by prepending letters, exact rational <Q_w> (Fractions).
Positive controls: `../../parallel/methods/s19_p9lin_d10_w222222222_k38.txt` (real, depth 10): 1.5e-59 through
order 9, 0.75 at order 10; `s11_p8lin_d8_w2112121_k42.txt`: 8.0e-76 through order 8, 1.0 at order 9
(`out_ctrl_s19.txt`, `out_ctrl_s11.txt`).
Result for the complex file (`out_check_k18_300.txt`):
- 128 nonzero a entries, all with j < i (strictly lower triangular); 17 b entries; no listed zero.
- Levels (longest chain of nonzero entries) [0,1,1,2,2,3,3,...,8,8]: depth 9, widths [1,2,2,2,2,2,2,2,2]; no entry
  between stages of the same level.
- Caterpillar defects, max relative per length: 5.1e-85 (|w|=0), ..., 7.5e-82 (|w|=8); all 511 words through order 9
  below 7.6e-82. Order 10 (|w| = 9, 512 words): max relative defect 1.07 (word AAAAAACAA; absolute 1.3e-4), so the
  tableau does not have linear order 10.
- Nodes as stated in the note: level 1: 0.00177 - 0.0307i and 0.0426 + 0.0454i; max |Im a| 112.2 (in column 1),
  max |Im b| 0.98, max |Im c| 0.25; c_17 = 1 - 2.4e-83 i.
These match the note's figures (7.5e-82, 1.07, levels, imaginary parts) exactly.

### 3.2 Own Newton iteration (`newton_a.py`, log `newton_320_650.log`)

Model: (*) in the c-free form, 144 complex unknowns, 255 equations, Jacobian by exact derivatives (left/right word
vectors; agrees with a central difference to 2e-212 at 320 digits). Procedure: float64 SVD of J at the file point
(sigma_114/sigma_1 = 2.5e-11, sigma_115/sigma_1 = 3e-17: a gap of 7.5e5 after 114); pivoted QR picks 114 free unknowns
(the other 30, all entries of A, held fixed: a slice) and 114 equations (cond 2e11); square Newton; after each step the
residual is evaluated on **all 255** equations.

| precision | step | max abs F over all 255 equations after the step |
|---|---|---|
| file point (85 digits) | 0 | 8.3e-83 |
| 320 digits | 1 | 3.3e-165 |
| 320 digits | 2 | 3.5e-317 |
| 650 digits | 3 | 2.9e-630 |
| 650 digits | 4 | 1.4e-651 (working-precision floor) |

The exponents double at each step (quadratic convergence), and the 141 equations not in the square subsystem follow
along, which a near-solution does not do (controls below). The refined point is 4.5e-83 from the file point (max abs
over the c-free coordinates); nodes, gaps and sizes unchanged (min same-level node gap 0.036, min |c| 0.0075, max |z|
81.1). Stored: `refined_point_dps650.txt` (c-free point, 650 digits).

**Rank.** Complete-pivoting elimination of the full 255 x 144 Jacobian at 650 digits at the refined point: pivots
110..114 = 2.9e-8, 1.9e-8, 1.2e-8, 5.5e-9, 3.8e-10, then pivot 115 = 1.0e-651, 116 = 3.9e-652. So rank 114 (real
rank 228 of 288, as the note says), tangent space of dimension 30.

**Local dimension.** Perturbing all 30 slice coordinates at once by random complex amounts of size eps and re-solving
(square Newton, then all 255 equations evaluated):

| eps | trial 0: final max abs F (all 255), distance moved | trial 1 |
|---|---|---|
| 1e-30 | 3.3e-321, 2.3e-30 (4 steps: 1.4e-61, 3.5e-111, 1.1e-219, 3.3e-321) | 3.2e-321, 2.6e-30 |
| 1e-15 | 5.0e-321, 2.3e-15 | 2.9e-321, 2.6e-15 |
| 1e-8 | 5.4e-321, 2.3e-8 | 2.7e-321, 2.6e-8 |
| 1e-3 | 3.4e-265, 2.3e-3 (slow phase for 8 steps, then quadratic: 6e-12, 8e-16, 6e-24, 6e-40, 3e-72, 2e-136, 3e-265) | 1.1e-18 after the 14-step limit (quadratic phase just begun: 3e-11 -> 1.1e-18) |
| 1e-1 | diverges (residual 5e12) | diverges (2e6) |

(320 digits; `pert_small/pert_k18.log` for eps <= 1e-8, `newton_320_650.log` for 1e-3 and 1e-1.)
So near the point there are solutions for every tested value of the 30 slice coordinates (2 random directions per size,
all 30 coordinates moved at once), consistent with a family parametrized locally by them: local dimension >= 30; with the tangent space of dimension 30, the point is a smooth point of a 30-dimensional component [N]. For
eps = 0.1 Newton diverges from the slice start (outside the basin; not evidence either way).

**Controls for the procedure.**
- Positive (real depth-10 method k38, 19 stages, 180 unknowns; `ctrl_pos/newton_pos_k38.log`): 5.4e-61 -> 6.7e-121
  -> 1.2e-229, rank 127 of 180 (pivot 127 = 8.2e-9, pivot 128 = 2.6e-230). Perturbing its 53 slice coordinates by eps = 1e-30, 1e-15, 1e-8 (2 trials each) gives
  solutions to 2e-232 or better (`pert_small/pert_k38.log`); at eps = 1e-3 Newton did not converge within 4 steps
  (I stopped that run), so the eps = 1e-3 success for k18 is more than this control shows.
- Negative (real depth-9 near-misses of the author's real search, workstation folder `rk_par_p9/out/sol_p9_w22222222_A0-99_C99_nodes_s1_k21.txt` and `_k25.txt`,
  converted by my `cfree_to_tab.py` to `neg_real_k21.txt`, `neg_real_k25.txt`; `ctrl_neg/*.log`): the square subsystem converges (to 1e-121 and 4e-242) but the
  residual on all 255 equations stays at 5.3e-13 (k21) and 1.3e-12 (k25); no clear rank gap (largest singular value
  ratio 2.3e2 for k21; pivots 1.1e-9 -> 1.7e-12 for k25). This is what a point without a nearby solution looks like,
  in contrast with k18.

Conclusion [N]: the file is a genuine complex solution to its 85 digits, on a smooth 30-dimensional component of the
complex solution set of (*). This is not an interval certificate; see Section 4.

## 4. From one complex solution to "the ideal is not [1]" [P given the solution]

Write the 255 equations with integer coefficients (multiply by the common denominator of the <Q_{wC}>, which is
9! = 362880 = 2^7 3^4 5 7 [X]). Let I = (f_1, ..., f_255) in Q[x].

(a) If z in C^144 satisfies all f_i(z) = 0, then 1 is not in I: otherwise 1 = sum g_i f_i with g_i in Q[x], and
evaluation at z gives 1 = 0. So a Groebner basis over Q is not [1], and no Nullstellensatz certificate exists. Correct
as stated in the note (given the existence of z).

(b) Primes. Let G be the reduced Groebner basis of I over Q for a fixed monomial order; G != {1} by (a). Take N = the
product of all denominators occurring in: the elements of G, the cofactors writing each element of G as a Q[x]-combination
of the f_i, the cofactors writing each f_i in terms of G (division by G), and the quotients used in reducing each
S-polynomial of G to 0. For a prime P not dividing N, all these identities reduce modulo P, so G mod P generates the
same ideal as the f_i mod P and satisfies Buchberger's criterion; hence it is a Groebner basis of I_P with the same
(nonconstant) leading monomials, and 1 is not in I_P. So I_P = (1) for at most the finitely many primes dividing N, as
the note says (its parenthetical reason, points over the algebraic closure of GF(P) for almost all P, is the same fact
via the Nullstellensatz). Consequently "emptiness modulo two primes, then certification over Q" cannot succeed for (*):
an [M] result [1] could only come from an unlucky prime, and the certification over Q would fail. Correct.

(c) Status. The premise is [N] (Section 3), so the conclusion is [P given N], as labeled in the note. Making it
unconditional would need an exact or certified point; an interval Newton (Krawczyk) proof for the 114 x 114 square
slice is feasible in principle, but it would not certify the other 141 equations: interval arithmetic can enclose their values near 0 but cannot
prove that they vanish exactly. I do not see a cheap rigorous route [H]; the note's
own remark in Section 3.1 says the same.

(d) Scope: see correction 1. The argument concerns the ideal of (*) only.

## 5. Other statements I checked in passing

- "255 equations, 144 unknowns, degrees up to 9": confirmed (equations: words of length <= 7, degree = |w| + 2 <= 9).
- "numerical rank of the Jacobian 228 of 288 (a complex family of dimension about 30)": confirmed and sharpened (Section 3.2).
- "max |z| unchanged (74.2)": in my c-free coordinates max |z| = 81.1 as a complex modulus; max |Im| of the c-free
  A entries is 74.2 (the 112 is in column 1, which the c-free form does not contain). Consistent.
- Not checked (outside my brief): Sections 3.0, 3.2-3.4 (real and relaxed searches), Section 4 (msolve runs).

## 6. Files (this folder)

- `check_tab_a.py`: tableau reader and caterpillar evaluator (mpmath). Outputs `out_check_k18_300.txt`,
  `out_ctrl_s19.txt`, `out_ctrl_s11.txt`, `check_refined_full_650.txt`.
- `newton_a.py`: c-free model, exact Jacobian, slice Newton, rank by complete pivoting, perturbation test.
  Logs: `newton_320_650.log` (k18, ranks, eps 1e-3 and 1e-1), `pert_small/pert_k18.log` (eps 1e-30, 1e-15, 1e-8),
  `ctrl_pos/` (k38), `ctrl_neg/` (k21, k25), `pert_small/pert_k38.log`.
- `ctrls.sh`, `pert.sh`: workstation launch scripts of the control and perturbation runs; `neg_real_k21.txt`,
  `neg_real_k25.txt`: the negative-control tableaux.
- `refined_to_tab.py`, `cfree_to_tab.py`: converters (c-free -> full tableau by (R1)).
- `refined_point_dps650.txt`: the refined c-free point (650 digits). `methods/s17_p9lin_d9_w22222222_complex_k18_refined650.txt`: the corresponding full
  tableau (stage 1 added by (R1)), lines "a i j Re Im" / "b i Re Im"; this is the same method as the note's file, to
  640 digits.
- Reproduce: `python3 check_tab_a.py FILE 300 10`; `python3 newton_a.py FILE 9 320 650 2` (about 20 min, one core);
  `EPS=1e-30,1e-15,1e-8 SKIPRANK=1 PSTEPS=10 python3 newton_a.py FILE 9 320 320 2`.
