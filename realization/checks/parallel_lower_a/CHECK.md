# Check A of `realization/parallel/lower/NOTES.md`: Proposition 4 and Observation 5

Date: 2026-12-11. Checker A. Scope: Section 3 (Proposition 4: the support argument, the width count, the joining,
the passage to Q, the corollary P_lin(p, p + 4p^{1/2} + 4) <= p^{1/2} + 1) and Section 4.1 (Observation 5, the
"depth-robust" cap at O(p^{1/2})), line by line, plus an independent computation. Lemmas 1-3, Section 4.2 and Section 5
were read only where Section 4.1 uses them; they are not checked here.
Labels: [P] checked by hand; [X] exact computation over Q; [M] exact computation modulo a prime; [Q] quoted; [H] reading.
Everything ran on the laptop (each run under 35 s and 0.6 GB); no workstation jobs.

## Verdict

**Proposition 4 holds, with corrections.** The support argument (a), the width count (b), the joining (c) and the
passage to Q (d) are correct in substance. My own program, written from the statements of Theorems 1-2 of
`../../quadratic/construct/NOTES.md` and Lemma 1 of `../../quadratic/lower/NOTES.md` without importing project code,
builds the method for R = 1..10 with two other primes and confirms all numbers of the table [M]. The corrections:

1. **z_s != 0 is not part of Theorems 1-2.** Proof (d) says that "Theorems 1 and 2 of construct state that they hold
   outside a proper algebraic subset". They do not cover the condition z_s != 0 (needed for the rescaling to c = A1,
   both inside a part and after joining; otherwise the repair of construct Section 4 adds stages and can break the
   schedule). For general R the proposition therefore rests also on the section "z_s != 0 [P]" of
   `../quadratic_construct/CHECK.md` (pipeline, no unit column in F_k, and joining). That proof was written by that
   checker and is marked there as needing a second reader; FINDINGS 53 relies instead on `ORDINARY.md`, which uses k
   extra stages and does not give 2 N1(k) stages with width R. I checked that the freedom that proof uses (adding null
   rows to the row rho of the *first* stage of a layer, generic nodes, generic extensions B_d in the join) is available
   under the restricted choices of Proposition 4: rho comes from rows of earlier layers, and the B_d enter only the block
   X and b. So the proof applies as used [P], but its own correctness is outside this check. For R <= 10 the issue does
   not arise: the computation exhibits a point with all z_s != 0 [M], which suffices by (d).
2. **"Linear order exactly p" is proved only for the computed R.** Section 0, item 2 says that for every R the method
   "fails at order p+1", with the label [P, with M witnesses]. The proof shows order >= p only; failure at p+1 is [M] for
   R = 1..10 (the note's runs and mine). Nothing in Sections 3-4 needs "exactly".
3. **Corollary arithmetic.** "R <= p^{1/2}" is false (p = 15 gives R = 4 > 3.87; also p = 23, 24, 33, ...). The correct
   bound is R < p^{1/2} + 1/2 (from R(R-1) + 2 < p); with it the steps are R^2 + 3R <= p + 4R - 3 < p + 4p^{1/2}, so
   P_lin(p, p + 4p^{1/2} + 4) <= p^{1/2} + 1 still holds [P; also checked for every p <= 10^5].
4. Proof (b) treats only f_{n-1} < k; when f_{n-1} = k the layer has n - k <= h - k = R - 1 stages. Trivial omission.
5. Section 4.1, imprecise remark: the counting bound is listed among the tools with c <= 1 ("loses a factor
   (p-1)/(D-1), even less"). Written as P_lin(p, p+Delta) >= f(p - c Delta) with f(m) = (S(m) - 1)/(m - 1) itself
   (S ~ a m^{3/2}), it needs c >= 2 (a p^{3/2}/(p+Delta) >= a (p - c Delta)^{1/2} to first order in Delta/p iff
   c >= 2); with f halved, c = 1 works (max over 0 <= x <= 1 of (1+x)(1-x)^{1/2} is 1.09 < 2). So "c <= 1" holds
   only after giving up a constant factor. The implication of Observation 5 holds for every fixed c, so the conclusion
   is unchanged.

**Observation 5 (claim (2)) holds as an implication [P]**; the statement that every tool of the project is of this form
is a reading [H] (correctly labeled so in the note), with correction 5.

## 1. Proposition 4, line by line

**(a) Support argument [P].** Notation: a *row* r (vector on stages) has order j and functional nu if
r w(A,C)z = nu(w(J,t)1) for |w| <= j (J = integration from 0, t = multiplication by t); Lemma 1 of LOWER adds stage s
with c_s = x, (row s of A) = g + m A_O, m = m'(C_O - x)^{-1}, and creates the row r_s = delta_s - m.
- supp(m) = supp(m') because C_O - x is diagonal and invertible (x is a new node).
- In the proof of Theorem 1, the first stage of layer n (i = f_{n-1} + 1) takes g and m' among the rows of order f_{n-1},
  which all exist after layer n-1; a later stage takes m' = -r_{i-1} (same layer) and g = sum of psi_{n'} q_u with
  n' = n-1-u <= n-1. I rechecked that these rows exist: layer n' contains the orders i' from f_{n'-1}+1 <= f_{n-1}+1 <= i-1
  to n', the polynomials p_{i'} (degrees n'-i' for i' >= i-1) span degree <= n'-i+1 = n-i-u, and for n' = 0 the
  polynomial q_u is 0 (degree bound 1-i < 0). So g is a combination of rows of layers < n.
- Induction: a row r of layer n' is supported on its stage and on supp(m'), i.e. on layers <= n'. Hence supp(g) lies in
  layers < n. m A_O is a combination of the rows of A at the stages of supp(m); those stages are in layer n (added
  earlier, rows supported on layers < n by induction) or in earlier layers (rows supported on even earlier layers).
  Column entries of m A_O at layer-n stages are 0 because no earlier stage depends on them. So row s of A is supported on
  layers < n, over any field. Correct as written.

**(b) Width count [P].** Layer n has n - f_{n-1} stages. If i* = f_{n-1} < k, then i*+1 is not counted in f_{n-1}, so
(i*+1) + r_{i*+1} - 1 > n-1, i.e. n - i* <= r_{i*+1} <= r_k = R. If f_{n-1} = k (not treated in the note), the layer
has n - k <= R - 1 stages. Step 0 holds stage 1 only. Computation: for R = 1..200 the maximum layer width is exactly R
and f_h = k; the stage count equals N1(k) for R <= 30 (`controls.py`). (The note checked R <= 60.)

**(c) Joining [P].** In the proof of Theorem 2, A' = [[A1, 0], [X0, A2]]; the change of coordinates
T = [[I, 0], [W, I]] gives lower-left block X0 + W A1 - A2 W and leaves A1, A2 unchanged; the rescaling by diag(z)
keeps supports. A2 = Pi At^T Pi (Pi the reversal): A2[i][j] != 0 means At[n-1-j][n-1-i] != 0, so
g2(n-1-i) < g2(n-1-j), so h - g2 of the reversed index is a schedule of A2. Part 1 at steps 0..h, part 2 at
h+1+(h-g2): 2(h+1) = 2(k+R) = p + 2R - 2 steps, at most R stages per step. Correct. The rescaling needs z_s != 0:
correction 1.

**(d) Over Q [P, with correction 1].** The argument "a polynomial with integer coefficients that is nonzero modulo P at
some point is not the zero polynomial" is right but loosely attached to a computation that makes particular choices in
non-unique solves. A direct version: lift the parameters to integers and run the same operations over Q with the same
pivot positions. The pivots, the z_s and the front ranks are nonzero modulo P, hence nonzero rationals, and all values
are P-integral and reduce to the modular ones. The solves at the first stage of a layer are consistent over Q because
the front rows span P_f^* (full rank modulo P implies full rank over Q); the other solves are consistent over Q by the
proof of Theorem 1. So the construction succeeds over Q at that point, Theorems 1-2 give order p over Q, and the
structural supports give the schedule over Q. Failure at p+1 and the longest chain transfer from P to Q because
nonzero residues come from nonzero rationals. This confirms (d).

**Table [M].** The note's run (`pipeline_layers.py 1 3 6 10 15 21`) reproduces its log exactly. My independent runs
agree with every entry (stages 2 N1(k), steps p + 2R - 2, width R, longest chain = steps for R >= 3); see Section 3.
One difference: my R = 2 method has longest chain 10 = steps, the note's has 8. The choices in the solves differ, so
the dependency patterns differ; both are consistent with the proposition (which bounds the depth from above).

## 2. Observation 5 (Section 4.1)

- The implication [P]. If P_lin(p, p + Delta) >= f(p - c Delta) for all p, Delta, with f nondecreasing, then
  Proposition 4 gives f(R^2 + R + 2 - 2c(R-1)) <= R. For any m pick the least R with R^2 + (1-2c)R + 2 + 2c >= m; then
  f(m) <= R = m^{1/2} + O(1) (constant depending on c). Correct. P_lin(p, D) is nonincreasing in D (a schedule in D
  steps is one in D+1 steps). The consequence "a bound on P_lin(p, p) growing faster than p^{1/2} must fail at depth
  p + 2R - 2" is a direct restatement of Proposition 4 and is correct.
- The reading [H]. Order <= depth, the prefix lemma with D = p + Delta (orders drop by Delta: words |w| <= p-1-a with
  a = D-1-m give order m+1-Delta), and Lemma 1 (2k becomes 2k + Delta) do lose one order per step. The counting bound
  has c <= 1 only up to a constant factor in f (correction 5). NOTES2 Lemmas 3.1-3.4 were not rechecked. None of this affects the conclusion, which
  holds for any constant c.
- The upper bound concerns linear order only; P(p) (classical order) is not capped by it. The note says so.
- Lower side of "Theta(p^{1/2}) at depth p + 4p^{1/2} + O(1)": the counting bound with S_lin(p) >= 0.236 p^{3/2} - O(p),
  which is a caterpillar-condition bound [Q, FINDINGS 50, `stage_bounds.md` line 38]. Correct.

## 3. Independent computation

`pipeline_check.py PRIME SEED K...` (no project imports; arithmetic modulo P < 2^27, int64 products in chunks):
1. builds one part as in the proof of Theorem 1: layers n = 1..h, stage i of layer n with order i (up to n, also above
   k) and functional psi_n p_i, psi_n = nu J^{h-n} for a random nu; first stage of a layer: g, m' solved among rows of
   earlier layers; later stages: m' = -r_{i-1}, g solved among rows of earlier layers;
2. tracks the structural support of each row of A (union over all rows with a nonzero coefficient in the solves, and the
   rows of A on supp(m)) and asserts that a stage of layer n is structurally supported on layers < n, and that every
   nonzero entry lies in the structural support; asserts the front f_n after each layer (rank of the functionals);
   asserts Az = Cz and all z_s != 0;
3. checks admissibility at k from the definition (closure of the pairs (w(A,C)1, w(J,t)1)) and that the part has
   N1(k) stages;
4. joins the part with itself by the formulas of the proof of Theorem 2 (y(q), W, X, b), asserts Az = Cz and that no
   z_s vanishes (no repair), rescales to z = 1;
5. checks the caterpillar conditions from the definition: b x = integral of q for a basis of the pairs with
   |w| <= p-1 (hold) and |w| <= p (fail);
6. checks the schedule (part 1 at its layer, part 2 at h+1+(h-layer of the reversed stage)) against every nonzero
   entry and against every structurally possible entry; counts steps and widths; computes the longest chain.

Results [M] (logs in `logs/`):

| R | p | stages | caterpillar \|w\|<=p-1 / \|w\|<=p | schedule valid (numeric, structural) | steps = p+2R-2 | max width | longest chain | primes (seed) |
|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 4 | hold / fail | yes, yes | 4 | 1 | 4 | 100000007 (1), 67108859 (7) |
| 2 | 8 | 14 | hold / fail | yes, yes | 10 | 2 | 10 | both |
| 3 | 14 | 36 | hold / fail | yes, yes | 18 | 3 | 18 | both |
| 4 | 22 | 74 | hold / fail | yes, yes | 28 | 4 | 28 | both |
| 5 | 32 | 132 | hold / fail | yes, yes | 40 | 5 | 40 | both |
| 6 | 44 | 214 | hold / fail | yes, yes | 54 | 6 | 54 | both |
| 7 | 58 | 324 | hold / fail | yes, yes | 70 | 7 | 70 | 67108859 (7) |
| 8 | 74 | 466 | hold / fail | yes, yes | 88 | 8 | 88 | 67108859 (7) |
| 9 | 92 | 644 | hold / fail | yes, yes | 108 | 9 | 108 | 100000007 (11) |
| 10 | 112 | 862 | hold / fail | yes, yes | 130 | 10 | 130 | 100000007 (11) |

Layer widths per part (R = 5): 1,1,1,2,2,2,3,3,3,3,4,4,4,4,4,5,5,5,5,5; the joined schedule is this sequence followed by
its reverse.

Controls (`controls.py`, `logs/controls.log`): classical RK4 satisfies |w| <= 3 and fails |w| <= 4, longest chain 4;
RK4 with one weight changed fails; the R = 3 method with one entry of A changed fails |w| <= 13; a schedule that puts a
part-2 stage at step 0 is rejected; the width count of (b) for R = 1..200.
`recheck_files.py` rereads the stored methods (R = 1..5, both primes) and repeats the order test and the longest chain.

## 4. Files and reproduction

Run in this folder (laptop, each under 35 s and 0.6 GB):

    python3 pipeline_check.py 100000007 1 1 3 6 10 15 21      # logs/run_P100000007_seed1.log
    python3 pipeline_check.py 67108859 7 1 3 6 10 15 21 28 36 # logs/run_P67108859_seed7.log
    python3 pipeline_check.py 100000007 11 45 55              # logs/run_P100000007_seed11_R9_10.log
    python3 controls.py                                       # logs/controls.log
    python3 recheck_files.py                                  # logs/recheck_files.log

`methods/`: the joined methods for R = 1..5 (residues modulo the prime in the file name, layout "a i j value",
"b i value", c = A1). Larger ones were deleted after the runs (several MB each, regenerated in seconds). They have linear
order only and live modulo a prime; they are not methods of classical order >= 9.
