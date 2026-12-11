# Check A of `effective_order/NOTES2.md` (line-by-line check)

Checker A, 2026-12-11. Checked: `realization/effective_order/NOTES2.md`, its programs `eff2/`, and the 54 method
files listed in `eff2/logs/check_new_p9_methods.log`. Background, not rechecked: `NOTES.md`, FINDINGS 171-172,
`checks/effective_order_a`, `checks/effective_order_b`. Not checked: the msolve runs of 3.1 (still running), the rank
table of 3.3 (`rightside.py`) and the structure data of 2.2 (`struct.py`).

Labels: [P] proved, [X] exact, [M] modulo a prime, [N] numerical, [H] hypothesis.
All computations ran on the workstation (`~/rk_chk_eff_a/`, core 8, one process, memory capped; each run took
under 5 minutes, peak memory under 100 MB). Notation as in NOTES2: alpha = character of the method, beta = conjugating
character, e = exact flow, g = beta^(-1), delta_chi(v) = chi([v]) + chi(v∘•) - chi(•)chi(v), d = b^T(A + C - I),
Gamma(v) = [v], T_m = {Gamma^j(v) : |v| <= m}.

**Verdict: holds with corrections.** All mathematical claims hold. The new bound S_eff^lin(9) <= 11 holds [N], and
the evidence is stronger than the note states (one independent refinement step at 150 digits brought the residual from
7e-103 to 1.5e-149). Corrections needed: one program cannot run where it is stored (`eff2/struct.py` shadows Python's
`struct` module); the wording of the proof in 3.2 needs fixing in two places; the claim "must use trees outside T_5"
needed an existence result, which I supply [N]; and some of the summary numbers in 1.3 are wrong. One of the 54 files,
`s13_p9_eff_d1_p9s13_cr11_1.txt`, is a 12-stage method with an unused 13th stage.

## 1. The g-form (NOTES2 3.1, `gen_gform.py`, `test_gform.py`)

**Algebra [P], holds.** In the Butcher group truncated at order p (a group: (chi*psi)(t) involves only trees of order
<= |t|), multiplying alpha*beta = beta*e by g on the left and on the right gives g*alpha = e*g, and the reverse step
works the same way. In g*alpha the method's character alpha sits on the trunk, so every equation is affine in alpha,
hence affine in b for fixed A and g. Terms with g(•) = 0 drop out. g(t) with |t| = p occurs in both products (full cut
in g*alpha, empty cut in e*g) and cancels. D(1) case: D(1) together with sum b = 1 (the order-1 equation) gives alpha
in H; Theorem 3 (p >= 3) then gives beta in H_(p-2), and Corollary 2 gives g = beta^(-1) in H_(p-2). Hence
g([v]) = -g(v∘•) for |v| <= p-2, which removes every single-child tree of order <= p-1. **Count at p = 7:** trees of
orders 2..6: 1+2+4+9+20 = 36; single-child trees [v] of these orders: T_1+...+T_5 = 17; 36 - 17 = **19** g-unknowns.
With c_2..c_6 (c_7 = 1), 15 a_ij (j >= 2) and 7 b_i, that gives 27 + 19 = 46 unknowns. The general case has 6 + 15 + 7 + 36 = 64.
Both counts agree with `genall.log`. The other sizes in `genall.log` also agree: (5, 6) 31 unknowns; (8, 8) linear D(1)
66 unknowns and 128 + 7 + 8 = 143 equations.

**`gen_gform.py`, line by line: correct.** Checked: the cut sums (g on the forest, alpha on the trunk; e on the forest, g on
the trunk; the full cut handled through `tr is None`; terms with a factor of order >= p skipped on both sides); g on
single-child trees replaced by -g(v∘•) in the d1 mode, with g([•]) = 0; a_i1 = c_i - sum_j a_ij; D(1) equations;
stability equations; Rabinowitsch and slices; no parentheses in the output (asserted in `poly_str`).
One point should be stated in the docstring: d1 fixes c_s = 1. This loses nothing only if b_s != 0, which holds when
s = p (b_s a_(s,s-1)...a_21 = 1/s! from the stability function). All d1 runs at s = p are therefore fine.

**`test_gform.py`, line by line: correct.** The tableau is Butcher's (lambda = 1/5, mu = 1/2): c = (0, 1/5, 2/5, 1/2, 1),
b = (1/6, 0, 0, 2/3, 1/6), and the D(1) defects are exactly 0. g is computed from (beta*g)(t) = 0 with the full and the
empty cut in `product_char`, and the inverse is asserted. The g-unknown order is rebuilt as in `build()` (the first
`gtrees = ...` line is dead code). The perturbation of a_54 changes c_5 in the general case. In the d1 case c_5 = 1
stays fixed, so a_51 absorbs the change; the perturbation is still detected. I reran it and got the same output as
`test_gform.log`. Minor: `val.get(str(x), 0)` silently puts 0 for a variable it does not know, so a misnamed variable
would not raise an error. Here every equation vanishes, so the names do match.

**Problem 1 (reproducibility).** `eff2/struct.py` shadows Python's standard module `struct`. Run from `eff2/` (Python
puts the script's directory first on `sys.path`), `test_gform.py` and `gen_gform.py` fail on importing sympy with
`AttributeError: module 'struct' has no attribute 'calcsize'` (`run_b.log`). The logs were evidently produced in
another folder (`genall.sh` runs in `~/rk_effective/eff2/gen/eff2`). I ran both from a copy of `eff2/` without
`struct.py` (`run_c.log`). **Fix:** rename `struct.py` (e.g. `stage_struct.py`) and update NOTES2 2.2 and 5.

**Extended test (mine) [N]: holds.** The author's test covers only (5, 5). `gform_qq.py` builds `gen_gform`'s systems over
QQ (by replacing the module's name `GF`). It evaluates every equation at stored methods with 60 digits, using g
computed by my own code (`indep.py`: own trees, brute-force cuts, beta by least squares). Results (`run_c.log`):

| method | system | unknowns, equations | max \|equation\| | after a_(s,s-1) += 1/7 |
|---|---|---|---|---|
| (6, 6) file 3 (not D(1)) | general + stab | 37, 43 | 5.8e-62 | 35 of 43 nonzero |
| (6, 6) file 1 (D(1)) | d1 + stab; general + stab | 28, 48; 37, 43 | 4.1e-61; 4.9e-61 | 37; 35 nonzero |
| (7, 7) linear C_1 | lin d1 + stab; lin + stab | 42, 77; 59, 71 | 2.6e-60; 1.2e-60 | 64; 62 nonzero |
| (7, 8) A_1 | d1 + stab; general + stab | 54, 99; 72, 92 | 1.7e-60; 4.9e-61 | 85; 83 nonzero |
| (8, 9) linear D_1 | lin d1 + stab | 75, 144 | 2.5e-61 | 128 nonzero |

So the generator is right at p = 6, 7, 8, in the general, D(1) and linear modes. In addition, `indep.py` checks the
g-form directly: for six methods (p = 6, 7, 9), max |gamma((g*alpha) - (e*g))| over |t| <= p is at most 3.5e-57,
for two different values of g on order p (`indep.log`). For the D(1) methods, the defects of g and of beta on
|v| <= p-2 are at most 3e-60.

## 2. Chain trees (NOTES2 3.2)

**Closure under cuts [P]: holds.** For a cut of Gamma^j(v) that cuts a chain edge, the trunk is a tall tree and the
single piece is Gamma^(j')(v) (an admissible cut cannot cut twice on one path). Otherwise the trunk is Gamma^j(R),
with R a root-keeping subtree of v, and the pieces are subtrees of v.

**Claim (exactly one condition per order n > m) [P]: holds, but the proof's wording needs two fixes.**
(a) "Taking v not a tall tree (each non-tall tree of T_m has a unique such representation)" is false as written:
Gamma^j([[•,•]]) = Gamma^(j+1)([•,•]), and both v are non-tall. The representation that works is t = Gamma^J(w) with w
of root degree != 1 (J maximal). It is unique, and |w| <= m because w is a subtree of any admissible v.
(b) The entries +1 sit at Gamma^J(w minus a leaf), which have canonical depth **>= J**, not exactly J. Root removal can
leave a single child, and the result can even be tall. The diagonal entry Gamma^(J-1)(w) has depth exactly J-1, so it
is -1 with no cancellation. Ordering rows by decreasing J gives a triangular block with diagonal -1. The tall column is
not the diagonal of any row, and the tall row is zero. So the rank equals the number of non-tall rows, and the count
is 1.
The remaining equation is the tall-tree condition. Its reduction to alpha = e on tall trees holds because the
restriction of characters to tall trees is a homomorphism onto a commutative group: (chi*psi)(tau_n) is symmetric
in chi and psi.

**Exact recount with my own code [X]** (`quot_a.py`, `quot_a.log`: L_n from my brute-force cuts, rational ranks,
p = 7..10, m = 3..6). It reproduces the table of 3.2 (p = 7: 7, 8, 12, 22; p = 8: 8, 9, 13, 23; p = 9: 9, 10, 14, 24),
and p = 10 gives 10, 11, 15, 25. In every case I also checked the structure used in the proof with (a) and (b): the
tall row is zero, each non-tall row has -1 at Gamma^(J-1)(w), and its other entries are positive and at depth >= J.
The author's `quot.py` gives the same table (`run_b.log`). The all-tree counts (49, 116, 287) and the caterpillar
counts (33, 65, 129) also agree.

**Use of Theorem 324B [Q, checked in Butcher 2016, pp. 201-202]: holds.** The proof uses b^T A^(p-4) X for
X = (C - c_4)(C - c_2)c, (C - c_4)Ac, A(C - c_2)c, A^2 c, and b^T A^(p-5) X for X = (C - c_5)A(C - c_2)c,
(C - c_5)A^2 c, A^2(C - c_2)c, A^3 c, (C - I)A^2 c. It also uses b^T A^(p-1) 1 = 1/p! (for c_2 != 0) and the
triangular structure. Each of these is a combination of conditions at Gamma^j(v) with |v| <= 5 and j >= p-5, at
orders p-2..p. So "uses only chain trees with |v| <= 5" is correct.

**Correction to the consequences.**
- "the argument gives nothing for effective order at any p" is correct for Butcher's argument as written: the values
  it needs at T_5 trees of order > 5 are not available, only the tall ones. Whether some other argument that uses
  only T_5 conditions could still prove s > p is a separate question.
- "**Any proof of S_eff(7) >= 8 must use trees outside every T_m with m <= 5**" needs more than the count: it needs a
  7-stage explicit method that satisfies every T_5 condition through order 7. By the claim, that means effective
  order 5 on all trees plus b^T A^(k-1) 1 = 1/k! for k = 6, 7. The note gives no such method. **I found one [N]**
  (`search75.py`, `run_c.log`; the method is `s7_effo5_stab7_seed1.txt`, refined to 4e-60 at 60 digits, coefficients
  <= 1.32). For it, all 35 equations on T_5 trees through order 7 hold to 2.3e-58, with beta solved order by order (tall beta
  set to 0, as the claim allows), while effective order 6 fails (13.8). With this method the statement holds [N]. For
  p >= 8 the analogous existence is not shown.
- "i.e. trees with branching below the root's child" does not describe the trees outside T_5. At order 6 they are the
  trees whose root has two or more children. At order 7 they are the trees whose first vertex with two or more children
  is the root or the root's child. Suggested wording: "trees whose first branching is at the root or at the root's
  child".

## 3. The cut-word framework is caterpillar-only (NOTES2 3.3)

**Logic: holds** (the conclusion is [N], because it rests on a numerical method). `superlinear/PROOF.md` (line 3) and
`writeup/proof/short_proofs.tex` (lines 45-46, 79) state that only the caterpillar conditions are used, over any
field of characteristic 0. The objects are the columns w1 and the rows bu for words in A and C, which are exactly
the caterpillar weights. An effective-order version would have as premises only the conditions alpha*beta = beta*e on
caterpillars (a cut-closed family, so beta enters only on caterpillars). These are the effective-order conditions for
y' = M(t)y.
The framework also assumes a tableau "with the fewest stages". This does not break the argument. If a 7-stage method
of effective order 7 for linear problems exists, a tableau with the fewest stages among those satisfying the same
conditions has at most 7 stages, satisfies every premise, and so refutes any claimed bound >= 8.
Such a method exists [N]: I rechecked `s7_p7_eff_cat_p7s7C_1.txt` with my own code (`indep.log`): residuals <= 2.5e-59
through order 7, and 1.0 at order 8 (minimum over beta on order 7). So the statement "no version of the framework can
show S_eff(7) >= 8" is correct, conditional on that [N] method, as the note says.

## 4. First defect order (NOTES2 3.4)

**[P]: holds.** From (*) (Theorem 3's proof; valid for |v| <= p-1):
delta_alpha(v) = -sum over cuts with nonempty forest of alpha(P) delta_beta(R), with |R| < |v|.
- For |v| <= m0 all those R have order < m0, so delta_alpha(v) = 0.
- For |v| = m0 + 1 (<= p-1, since m0 <= p-2) only |R| = m0 survives. The forest is then a single vertex, i.e. a leaf
  cut, and alpha(•) = sum b = 1. This gives the leaf-sum formula.
- The left side is not zero because N has full column rank (NOTES.md Theorem 3, as corrected by checker b).
- The consequence d ⟂ A^k 1 (k <= m0-1) is right. When s = p the vectors are independent, because (A^k 1)_(k+1) =
  a_(k+1,k)...a_21 is nonzero: b_s a_(s,s-1)...a_21 = 1/s! by the stability function.

**Numerical test [N]** (`item4.py`, `run_c.log`, the 8 stored (6, 6) methods):
- (*) holds to 1.2e-60, and d^T Phi(v) = delta_alpha(v) to 6e-61.
- D(1) files 1, 2, 6, 8: delta_beta = 0 through order 4 (m0 undefined, as Theorem 3 requires).
- Non-D(1) files 3, 4, 5, 7: m0 = 1, and the leaf-sum identity at order 2 holds to 2.4e-61.
- d^T c = -2 beta([•]) = 0.0184932, 0.00863977, -0.0188509, 0.0275594, as stated in the note.

## 5. The 54 methods (NOTES2 1.3, 1.4)

**Checker b rerun [N]: holds.** I ran `checks/effective_order_b/check_methods.py` on all 54 files (`check_methods_54.log`,
80 s). All 54 pass, and the 54 result lines are identical to `eff2/logs/check_new_p9_methods.log`
(`/usr/bin/diff` of the sorted lines). Ranges: residual through order 9 from 2.5e-57 to 1.2e-54; at order 10 from 0.060
to 52.1, so the effective order is exactly 9. Checker b solves the order-10 square triangular subsystem for beta on
order 9 (unique), so a nonzero remainder means inconsistency.

**`s11_p9_eff_vpcat_p9s11r20_1.txt`, S_eff^lin(9) <= 11 [N]: holds.**
- Own code (`indep.py`, `indep.log`): least-squares beta order by order on caterpillars.
  - max |gamma F| per order: 1.6e-61 ... 2.4e-58 through order 9.
  - At order 10, after minimizing over beta on order 9 (128 unknowns, 256 equations): 0.372. So the effective order
    for linear problems is exactly 9.
  - beta agrees with the file's to 2.3e-61 (127 values).
  - Classical order on caterpillars is 4; D(1) holds to 6e-61; c_11 = 1; sum b - 1 = 1.6e-61.
- Independent refinement (`refine_s11.py`, 150 digits; unknowns A, b and beta on caterpillars of orders 2..8, 193 in
  all; 256 residuals; my own trees and cuts; `refine_s11.log`).
  - The file's values give 7.33e-103, reproducing its header.
  - One Levenberg-Marquardt step (|dx| = 1.6e-102) gives **1.47e-149**, i.e. the 150-digit working precision. Two
    more steps (|dx| <= 2.6e-113) leave it at 1.1-1.6e-149. The refined tableau differs from the file's by at most
    1.6e-102 (146 s, 56 MB).
  - A near-miss would have stalled at its own nonzero minimum. This is therefore strong evidence that an exact
    solution lies within about 1e-102 of the file's point [N; not an interval proof].
- Coefficients: max |a_ij|, |b_i| = 9.824; min |b_i| = 0.058, so all 11 stages influence the result (`reduc54.log`).
- Nodes as stated; smallest gap 0.00648 (stages 3 and 6), then 0.00691 (8, 9); not confluent.
- Explicit: the reader asserts a_ij = 0 for j >= i.
- [H] remark of 1.4: the D(1) count gives 64 conditions (orders 2..9) for 54 parameters, so this solution lies on an
  overdetermined system. That makes the convergence to 1.5e-149 the relevant evidence against a near-miss.

**Corrections to the summary numbers in 1.3** (`gaps54.log`, `reduc54.log`; 40 digits):
- "smallest gap 2.4e-5 to 1.3e-2": the largest smallest-gap is **3.1e-2** (`s12_p9_eff_d1cat_p9s12r23_1`), and
  `s13_p9_eff_d1_p9s13_cr13_1` has 2.4e-2. So the range is 2.4e-5 to 3.1e-2.
- "16 further methods have a gap below 1e-3": there are 16 such methods in total, including the 2.4e-5 one. The pairs
  involve stage 1 in 7 cases, but only 5 are the pair (1, 2), so "mostly c_2 of order 1e-4" overstates it.
- `s12_p9_eff_d1cat_p9s12r20_1`: c_10 = c_11 to 60 digits; rows 10 and 11 differ (max difference 14.8), and b_10, b_11
  are nonzero. As stated.
- "All satisfy D(1) to 1e-60": the largest D(1) defect is 6.3e-60 and |c_s - 1| reaches 4.7e-60. "to about 1e-59" is
  accurate. beta agreement: max 2.4e-59.
- **`s13_p9_eff_d1_p9s13_cr11_1.txt` is a 12-stage method.** b_12 = -3.0e-145 and a_(13,12) = 2.4e-144, so stage 12
  influences nothing. Deleting it leaves a (9, 12) method. No bound changes (S_eff(9) <= 12 was known), but the table
  in 1.3 should count it with (9, 12), or note it. Every other file uses all its stages. The full-tree (9, 12) and
  (9, 13) files have zero weights b_2..b_4 (or b_2, b_3), as expected for the K-pattern.
- Provenance (minor): the c3k3 (9, 12)/(9, 13) and d1cat files come from searches not listed among the 21 jobs of the
  table in 1.1. The file headers give their seeds.

## Files (in `realization/checks/effective_order2_a/`)

Programs: `indep.py` (independent effective-order and g-form test), `gform_qq.py` (generator test over QQ),
`quot_a.py` (exact T_m counts and proof structure), `search75.py` (7-stage method for the T_5 conditions),
`item4.py` (first defect order), `refine_s11.py` (150-digit refinement), `gaps.py`, `reduc.py`; drivers
`run_check54.sh`, `run_indep.sh`, `run_b.sh`, `run_c.sh` (workstation paths).
Logs: `check_methods_54.log` (checker b on the 54 files), `indep.log`, `run_b.log` (author's `quot.py`; shows the
`struct.py` failure), `run_c.log` (author's `test_gform.py`, `item4.py`, `search75.py`, `gform_qq.py`), `quot_a.log`,
`gaps54.log`, `reduc54.log`, `refine_s11.log`. Method: `s7_effo5_stab7_seed1.txt` (effective order 5, not a stage-bound
result).
