# Check of the three-halves caterpillar bound

Checked: `cgpt/caterpillar-three-halves-bound.md` (the note) and `writeup/three_halves/caterpillar_stage_bound.tex` (the
LaTeX). Date: 2026-12-07. Neither file was edited. `realization/cat10_theory/` was not read.

Labels: **[P]** re-derived here by hand; **[E]** computed exactly (integers modulo a prime, or rationals);
**[N]** numerical, high precision; **[Q]** quoted from a source I read.

## Verdict

**Correct.** I re-derived every step and found no gap: the bounds s_* >= ceil(3p/2)-2 (p >= 5) and
s_* >= ceil(3p/2)-1 (p >= 10) hold over every field of characteristic 0, for every integer m >= 0. No fix is needed
for correctness. Five small changes of wording are listed below. This is a check by hand supported by computation, not a
formal (Lean) verification.

The supervisor's claim about equality at (10,14) is **confirmed**, and equality forces more (last section).

## Notation

As in the note: S_k is the span of the pairs (w1, what 1), |w| <= k; E_k its first components; F_k = {v : (v,0) in S_k};
V_j the reverse rows; q = floor(p/2); Y = I-C. I also use N_k = {P : (0,P) in S_k}, so separation through k means N_k = 0, and
dim E_k + dim N_k = k+1+dim F_k always.

## Step-by-step status

| # | Step | Status | What was checked |
|---|---|---|---|
| 1 | Normalization of the first weight; truncation at s_* | ok [P] | Positive-length word vectors vanish at stage 1, so L_1 enters only the empty-word test. Lc = ell_m(t) != 0 and c_1 = 0 give s_* >= 2, so changing L_1 keeps s_*. |
| 2 | Separation, 2k <= p | ok [P,E] | Tests L C^a, a <= k-1, on S_k: length at most 2k-1 <= p-1. deg Q <= k-1 and k tests: square Gram matrix of t(1-t)^m/m!, positive definite over the reals, so a positive rational determinant for all m, k. Checked exactly for m <= 15, k <= 12. |
| 3 | dim E_k = k+1+dim F_k | ok [P] | P(c) in F_k gives (0,P) in S_k. |
| 4 | U invariant under D implies invariant under D^dagger | ok [P,E] | D^dagger is a polynomial in D by interpolation at the distinct diagonal values, over K itself. |
| 5 | Nilpotence step | ok [P,E] | z is congruent to alpha D^dagger A z modulo U, and D^dagger A is strictly lower triangular and preserves U. 3000 random exact cases with zero and repeated diagonal entries, 1536 of them with U a proper subspace. |
| 6 | F_1 = 0, d != 0, strict growth F_j to F_{j+1}, 1 <= j < q | ok [P] | j >= 2 is needed so that d is in F_j; j = 1 is the case d != 0. Used only for j < q. (It holds for all j <= p-2: c in F_j already contradicts Lc != 0.) |
| 7 | V_j E_k = 0 for j+k+2 <= p | ok [P] | h_1 on E_k has length k+1 and h_2 has length k+2; each factor A or Y adds one. All lengths are at most p-1. |
| 8 | Strict growth of V_j; dim V_j >= j + [h_1 != 0] | ok [P] | A plateau contains h_2, hence LY, but V_i 1 = 0 (needs i+2 <= p) and LY1 = ell_m(1-t) != 0. This uses the empty-word test. Includes V_0 = 0. |
| 9 | Even p = 2q | ok [P] | E_q against V_{q-2}, with (q-2)+q+2 = p. |
| 10 | Odd p, h_1 != 0 | ok [P] | E_q against V_{q-1}, with (q-1)+q+2 = p. |
| 11 | Odd p, h_1 = 0 | ok [P] | Last entry of h_1 is -L_s(1-c_s), so c_s = 1 and Ae_s = Ye_s = 0; every generator of V_{q-1} kills e_s. Tests L C^a e_s = L_s for a <= q, length 2q = p-1. Differences give q equations for deg Q <= q-1 with weight t(1-t)^{m+1}. Q = 0, then L_s = 0, a contradiction. |
| 12 | Reduction to an irreducible tableau | ok [P,E] | Removing the last dependent stage keeps all positive-length vectors on the other stages; the new first column restores the row sums. Irreducibility depends on A only, so resetting L_1 afterwards does no harm. A solution with the fewest stages has s_* = s. Tested on 50 planted redundant stages. |
| 13 | W_{r+1} = K e_1^T on an irreducible r-stage prefix | ok [P,E] | My induction agrees with the LaTeX. x = 0 and x != 0 are both covered; m_2(u) = 2uAc = 0 needs r >= 2. |
| 14 | Restriction isomorphism F_k to K^{k-1}, k = 4, 5 | ok [P] | W_{k+1} is the annihilator of F_k restricted to k stages. |
| 15 | Five-stage classification | ok [P,E] | See below. |
| 16 | Branch "two consecutive zero moments" | ok [P] | v_i has budget 4 since i <= 4; both differences lie in F_5 and vanish on stages 1-5, so they are 0. The second forces v_{j+1} = 0, against separation at degree 4. |
| 17 | Branch "geometric moments" | ok [P] | uC = c_5 u on all stages since u_1 = 0. u kills F_4 + CF_4 but not F_5, and dim F_5/F_4 = 1, so CF_4 is in F_4. |
| 18 | Lemma "abscissae" | ok [P,E] | See below. |
| 19 | dim F_q >= q for p >= 10 and the final numbers | ok [P] | 14, 16, 17, 19, 20, 22 at orders 10-15. |

**Step 15, all cases [P].** Let x = c_5, v = uA.
m_2 = m_3 = m_4 = 0: alternative 1. Otherwise the cut relation applies and v_4 != 0.
*x = 0:* (k - lambda) m_k = 0 for k = 2, 3, 4, so exactly one of these moments is nonzero. If it is m_2 or m_4, alternative 1.
If it is m_3, then lambda = 3, the relation for v gives c_4 = 0, and stage 4 gives 3 v_4 = 0, a contradiction.
*x != 0:* m_{j+1} = 0 implies m_j = 0. So m_4 = 0 gives all zero, m_3 = 0 gives m_2 = 0 (alternative 1), and in the remaining case
m_3 m_4 != 0, x(R-S) = c_4(R-S) = 1, c_4 = x, lambda v_4 = 0, lambda = 0.
Zero nodes, repeated nodes and zero moments are therefore all covered; no distinctness of nodes is used.

**Step 18 [P].** The number of x whose block indicator is not in U is at least 5, because the polynomials of degree at most 4 are
independent modulo U and lie in the span of the indicators. (Three represented abscissae would be enough.) Last indices at different
abscissae differ, because the blocks are disjoint, so the ordering is strict. i_0 = 1 because e_1^T kills U. A second
derivation: since r kills U, on polynomials a_eta acts as mu a_xi + beta (evaluation at xi) + alpha (evaluation at 0). Testing on c, c^2, c^3
gives a system with augmented determinant xi^4 eta^2 (eta-xi)^2 / 24, which is nonzero [E]. The hypothesis
dim F_5/F_4 = 1 is essential: I built tableaux with CF_4 in F_4 and separation through degree 4, all with dim F_5/F_4 = 4 [E], and
Zhang's two 16-stage order-10 methods have CF_4 in F_4 with dim F_5/F_4 = 2 [N].

## Comparison with the cited project results

| Cited | Says what is needed? |
|---|---|
| `lem:red` (redundant stage) | Yes. It is stated for the positive-length conditions only; the note resets the first weight separately. |
| `lem:W` / Lean `lemW` | Yes. Their W_q uses words of length <= q-2 applied to c, that is, length <= q-1 applied to 1. So W_{k+1} annihilates F_k. Hypotheses: irreducible, characteristic 0. |
| `prop:cut`, `prop:geom`, `prop:supp` | Yes. (i) S in {1,2} gives m_3 = m_4 = 0; (ii) S in {1,4} gives m_2 = m_3 = 0; (iii) geometric. uC = c_5 u is *not* in the statement of `prop:supp`; it needs lambda = 0 from `prop:geom` inserted in `eq:cut`. The note does this. |
| Lean `Blocks/Diag.lean` | `diag_supp` and `diag_geom` give only the moments. The vector identity is `geom_step` (cutLam = 0) with `cut_vec`. No `sorry` in the `lean/RKBound/P2/` and `P2/Blocks/` files I searched; I did not rebuild them. |
| `thm:linear` | Yes, for real tableaux: order p on linear non-autonomous systems is equivalent to b1 = 1 and the caterpillar conditions. |
| Zhang, revision 3bfc18ab [Q] | The file exists, has the quoted title, inequality (1), and the noninvariance argument. Attribution is accurate. |

## Computations

**Real methods** (`check_methods.py`). For each method the script asserts the order conditions and steps 2, 3, 6-11, 19, inequality (1) and the statement of lemma 18.
Rows b A^m give tests with m up to 6. No assertion failed.

| Method | Arithmetic | dim F_1..F_q | dim V_0.. | s minus (1) |
|---|---|---|---|---|
| Butcher (5,6) | [E] | 0,1 | 0,1 | 0 |
| four points of Cat(5,6), one with c_6 = 0.9703 and h_1 != 0 | [N] | 0,1 | 0,1 or 1,2 | 0 |
| Butcher (6,7); three points of Cat(6,7) | [E]; [N] | 0,1,2 | 0,1 | 0 |
| four points of Cat(7,9) | [N] | 0,1,2 | 0,1,2 | 0 |
| Cooper-Verner (8,11) | [E] | 0,1,2,4 | 0,1,2 | 0 |
| (9,13), three methods (Khashin or Moenius type) | [N] | 0,1,2,4 | 0,1,2,3 | 0 |
| (9,13), two methods (`reduced_seed2_57`, `typeA_fixed`) | [N] | 0,1,2,3 | 0,1,2,4 | 1 |
| Stepanov (10,15) | [E] | 0,1,2,4,6 | 0,1,2,3 | 0 |
| Zhang (10,16), two methods | [N] | 0,1,2,4,6 | 0,1,2,4 | 1 |
| Zhang (11,17) | [N], 35 digits | 0,1,2,3,**5** | 0,1,2,3,5 | 1 |
| (11,18) | [E] | 0,1,2,4,6 | 0,1,2,3,5 | 1 |
| (11,20), (11,21) | [N] | 0,1,2,4,6; 0,1,2,4,7 | | 3 |

So dim F_5 = 5 occurs: the surplus lemma is sharp. "[E]" means modulo a prime of about 61 bits; ranks modulo a prime can only
be too small, and only with tiny probability. In the [N] rows accepted pivots exceed 1e-5 and rejected ones are below 1e-28.

*Incomplete:* I also tried to refine stored float64 methods to 75 digits. Two (10,15) files (`structgeo_k0`, `k1014`) converged and passed, but with accepted
pivots as small as 3e-17, so their ranks are weaker evidence. `s13_p9_reducedgeo_seed913_1634` and one further (10,15) file
(`structgeo_k1031`) did not converge, and I stopped a run on `structperf_k790`. This concerns my refinement, not the theorem.
A random search for new points of Cat(8,11) was stopped without a result; the Cooper-Verner method covers that case.

**Attempt to break the surplus lemma** (`closure.c`) [E]. If dim F_5 = 4, every later stage is determined by its node and four
numbers, linearly for a given node, and adding stages only helps. A closure computation therefore finds the largest possible dim E_5
over F_p for each five-stage prefix; a counterexample needs 10. This does not use the note's two-branch argument.

| Degree k | Field | Prefixes with dim F_{k-1} = k-2 | Largest dim E_k | Needed |
|---|---|---|---|---|
| 3 (control) | F_5, F_7, F_11 | 23, 47, 119 | 6 | 6 |
| 4 (control) | F_5, F_7, F_11, F_13 | 106, 330, 1352, 2250 | 8 | 8 |
| 5 | F_7, all 7^9 prefixes | 768 | 7 | 10 |
| 5 | F_11, F_13, all prefixes with dim F_3 = 2 | 4348, 7884 | 7 | 10 |

A run over F_17 was stopped after about 20 minutes without finishing, so it gives no information; F_19 was not started.
The controls show that the method finds such tableaux when they exist. The same runs check steps 13 and 15 on every irreducible prefix
visited; all three moment classes occur. Prefixes are normalized by c_2 = 1. These are exhaustive statements over the finite fields
listed. They are evidence for, not a proof of, the characteristic-0 lemma.

## Suggested changes (none affects correctness)

1. LaTeX, Lemma 3 (Zhang's count), hypotheses are implicit. Replace "If \(p\ge5\), \(q=\lfloor p/2\rfloor\), and \(L_s\ne0\), then" by
   "Under the hypotheses of Theorem~\ref{thm:main}, let \(q=\lfloor p/2\rfloor\) and suppose \(L_s\ne0\). Then".
2. LaTeX, proof of Lemma 4. Replace "It suffices to treat \(m_3m_4\ne0\)." by "If \(m_4=0\), then \(m_2=m_3=m_4=0\), and if \(m_3=0\), then
   \(m_2=m_3=0\); both are in the first alternative. So let \(m_3m_4\ne0\)."
3. LaTeX, proof of Lemma 5. After "There are at least five such \(x\)" nothing is wrong, but add before "Let \(\xi,\eta\)": "The indices \(i_x\) are distinct
   because the blocks are disjoint."
4. Note, "Dependencies". Replace "The weight and diagonal-block results have Lean counterparts in" by "The weight and diagonal-block results have Lean counterparts (`lemW`; `diag_supp` for
   the moments, and `geom_step` with `cut_vec` for \(uC=c_5u\)) in".
5. Both files say Zhang proved the same bounds for all rooted trees. That is true of the cited file, which itself says it does not improve
   his characteristic-zero table. Add: "Stronger bounds are stated in the same repository for the full order conditions in characteristic
   zero (for example 17 at order 11)." Source for the numbers: `realization/PLAN.md`; I did not check those proofs.

## What equality forces at (10,14)

Let (A,L) be a 14-stage point with the weight (1-t)^m/m!. **All four claims are confirmed [P].** Since 13 stages are impossible,
L_14 != 0 and the tableau is irreducible. Then 14 >= dim E_5 + dim V_3 >= (6+5) + (3 + [h_1 != 0]), so

- dim F_5 = 5, dim V_3 = 3, h_1 = 0 (for m = 0 this is D(1): bA = b(I-C)), and c_14 = 1.

Equality also forces the following [P]; the last two items are for m = 0.

- dim V_0, ..., V_3 = 0, 1, 2, 3. In particular h_2, h_2A, h_2Y span only two dimensions.
- E_5, E_6, E_7 are exactly the annihilators of V_3, V_2, V_1, of dimensions 11, 12, 13, and E_8 = K^14. (E_k grows strictly until it is
  everything, by irreducibility.)
- dim F_4 is 3 or 4, and dim F_2 = 1.
- e_14 lies in E_5, since V_3 kills it. With P_5 the Legendre polynomial,
  **e_14 - 2 b_14 c P_5'(2c-1) lies in F_5** (componentwise in c). Reason: the polynomial of e_14 is tQ with deg Q <= 4, and the
  tests b C^a, a <= 4, make Q orthogonal to degree 3 for the weight t(1-t); its integral against 1 is b_14.
- dim N_6 = 2. Applying C-I and A to e_14 gives the elements t(t-1)P_5'(2t-1) and J(tP_5'(2t-1)) of N_6. They are independent (they vanish to
  orders 1 and 2 at t = 0), and N_6 has dimension at most 2 by the tests b C^a, a <= 3. Generating from them [E],
  dim N_6, ..., N_9 = 2, 4, 6, 8 and dim F_6, ..., F_9 = 7, 9, 11, 12.

I checked the formula for e_s and the description of N_{q+1} exactly on the (6,7), (8,11) and (10,15) methods above, where e_s is in E_q too.
These conditions are consistent with each other; I found no contradiction, so this does **not** decide whether Cat(10,14) is empty.

## Scripts (run from `realization/checks/`)

- `python3 check_methods.py exact`; `python3 check_methods.py hp`; `python3 check_methods.py cat points/cat*.txt`;
  `python3 check_methods.py f64 FILE...`
- `python3 lemmas.py`: Gram determinants, steps 4, 5, 12, 18, and the equality statements.
- `python3 solve_cat.py p s n seed prefix`: produced `points/` (seed 1).
- `cc -O2 -o closure closure.c`; `./closure 3 p all 0 0`; `./closure 4 p all 0 0`; `./closure 5 7 all 0 0`; `./closure 5 p prune 0 0`.
- `lib.py`: arithmetic, word spaces, readers. It uses no project code.
