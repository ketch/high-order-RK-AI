# Check A of `realization/rkn/order10/NOTES.md` (RKN order conditions, structure)

Checker A, 2026-12-11. Scope: the [N] claims that the stored methods `rkn/order10/methods/s10_p10_*.txt` (12 files)
have order 10 with 10 stages and `s9_p9_full_91_483.txt`, `s9_p9_full_91_2315.txt` have order 9 with 9 stages, for
y'' = f(t, y); and the structural claims about them (explicitness, stage count, nodes, weights). Not in scope: the
searches, success rates, Jacobian ranks, the Kepler and step-size tests, the literature claims beyond the one
quotation below. No code of the author was used or read (`check_method.py`, `check_rkn.py`, `rkn_trees.py`,
`rkn_prog_exact.py`, the Julia files); only the method files and the notes.

Labels: [N] numerical (high-precision floating point), [X] exact, [Q] quoted (location given), [H] interpretation.
Notation as in `rkn/NOTES.md` Section 0: A = abar (strictly lower triangular), c nodes, d = y' weights (HNW's b),
b = y weights (HNW's bbar); s stages, order p. rho(t) = order of an SN-tree t, gamma(t) its density.

## Verdict

**Holds, with two small corrections to Section 6** (listed below). Every stored (10, 10) method satisfies all 439
SN-tree conditions of order 10 to 1e-62 or better (raw residuals; 3e-81 for `s10_p10_H_1_1250.txt`), and some
condition of order 11 fails by 2e-6 to 3e-4; both (9, 9) methods satisfy all 230 conditions of order 9 to 1e-66 and
1e-70, and fail at order 10 by 4e-6 and 2e-5 [N]. A second, tree-free check (Taylor coefficients of the local
error, computed exactly as truncated power series in h at 150 digits, for random smooth non-autonomous f) agrees
for the six files where it was run [N]. All methods are explicit, use all their stages, have no two
equivalent stages (not reducible), and match the stated nodes, c_1 = 0, c_s = 1, c_3 = 2 c_2, d_2 = 0 [N]. As in the
notes, this is numerical evidence, not a certificate.

## 1. Order conditions generated from HNW Section II.14

Program `rknchk.py` (written for this check). Source: HNW I (`literature/hairer vol1.pdf`), Definitions 14.2, 14.7,
14.11, Theorem 14.12 (book pp. 286-291) and Table 14.3 (p. 292) [Q]. An SN-tree is a fat root whose sons are meagre;
a meagre vertex is either an end-vertex or has exactly one son, which is fat. Canonical form T = (m, kids): m meagre
end-vertices at the root and a multiset of SN-trees, each hanging from the root through one meagre vertex. Then
rho(T) = 1 + m + sum(1 + rho(kid)), gamma(T) = rho(T) prod (1 + rho(kid)) gamma(kid) (formula (2.17), counting all
vertices), Phi_i(T) = c_i^m prod_kid sum_j a_ij Phi_j(kid) (Definition 14.7). Order p iff
d Phi(t) = 1/gamma(t) for rho(t) <= p and b Phi(t) = 1/((rho(t)+1) gamma(t)) for rho(t) <= p - 1 (Theorem 14.12).

**Counts** [X]: SN-trees per order 1..12: 1, 1, 2, 3, 6, 10, 20, 36, 72, 137, 275, 541 (enumeration, and
independently from the generating function x/(1-x) prod_T (1 - x^(1+rho(T)))^(-1); both agree). Against the book:
Table 14.3 lists 1, 1, 2, 3, 6 SN-trees of orders 1-5 with gamma values {1}, {2}, {3, 6}, {4, 8, 24},
{5, 10, 20, 30, 60, 120}; the program gives the same counts and the same gamma multisets. Conditions: order 9:
151 + 79 = 230; order 10: 288 + 151 = 439 (the notes say 439). The book gives no counts above order 5.
**Hairer 1982, abstract (p. 83), says "440 algebraic equations" for a tenth-order method** [Q]; I count 439 and cannot
explain the difference of one from the paper (it may be a different convention for counting) [H]. It does not
affect the verdict: the tree-free check of Section 2 does not use the tree list.

**Controls** (`controls_out.txt`), all at 150 digits [N]:
- RK -> RKN (A_RKN = A^2, b = b_RK A, d = b_RK; HNW p. 290 and Exercise 3): classical RK4 gives order 4 exactly
  (residuals 0), order-5 residual 0.0125. Stepanov's 15-stage order-10 RK method (`data/stepanov15_order10.txt`,
  decoded from its exact algebraic form to 150 digits) gives all order-10 conditions to 1e-149 and an order-11
  residual 2.3e-6. This exercises every tree, including those with fat end-vertices.
- Nystrom's (4, 5) method (HNW Table 14.2, `rkn/methods_known/nystrom_o5_s4.txt`): order 5 to 1e-152, order 6 fails
  (1.1e-3). Hairer 1977 (8, 8) (`methods_known/hairer1977_o8_s8_table7.txt`, fractions): order 8 to 2e-152, order 9
  fails (1.8e-5).
- Hairer 1982 Table 2 (11 stages, order 10): the 20-digit transcription in `methods_known/` satisfies order 10 to
  6e-21; the author's refined copy `order10/methods/ref_hairer1982_o10_s11_table2.txt` to 3e-77; order 11 fails
  (1.7e-6) for both.
- Negative controls on `s10_p10_H_1_2883.txt`: a_53 + 1e-30 gives max residual 1.9e-31; a_{10,9} + 1e-50 gives
  3.4e-52; c_4 + 1e-40 gives 6.8e-41; d_7 + 1e-60 gives 1.0e-60. The program detects perturbations of each kind of
  coefficient at the size of the perturbation.

**Targets** (`targets_out.txt`; raw residuals, max over all conditions of order <= p; "next" = max over the
conditions d Phi with rho = p + 1 and b Phi with rho = p) [N]:

| file | p | max residual, order <= p | next order | max gamma-scaled (`gscaled_out.txt`) |
|---|---|---|---|---|
| s10_p10_H_1_1250 | 10 | 2.9e-81 | 3.0e-4 | 5.7e-75 |
| s10_p10_H_1_1639 | 10 | 9.3e-78 | 3.7e-6 | 6.7e-72 |
| s10_p10_H_1_1659 | 10 | 9.0e-78 | 6.5e-6 | 3.2e-71 |
| s10_p10_H_1_2033 | 10 | 1.1e-62 | 7.2e-5 | 1.9e-56 |
| s10_p10_H_1_2624 | 10 | 1.5e-66 | 5.0e-5 | 4.8e-60 |
| s10_p10_H_1_2883 | 10 | 4.1e-78 | 2.6e-5 | 3.9e-72 |
| s10_p10_HR69_1_1376 | 10 | 3.2e-78 | 1.2e-4 | 2.0e-72 |
| s10_p10_HR69_1_1628 | 10 | 5.2e-69 | 1.6e-4 | 1.9e-62 |
| s10_p10_HR69_1_209 | 10 | 1.9e-76 | 2.0e-6 | 1.1e-70 |
| s10_p10_HR69_1_2352 | 10 | 1.4e-71 | 1.2e-4 | 5.1e-65 |
| s10_p10_HR69_1_2672 | 10 | 1.8e-77 | 2.2e-5 | 4.3e-71 |
| s10_p10_HR69_2_193 | 10 | 4.8e-64 | 1.8e-5 | 1.7e-57 |
| s9_p9_full_91_483 | 9 | 4.1e-66 | 3.8e-6 | 1.6e-61 |
| s9_p9_full_91_2315 | 9 | 1.2e-70 | 1.5e-5 | 2.9e-67 |

(The gamma-scaled column is an upper bound for order p, exact max for orders < p.) The files store about 80
significant digits, but only `1250` and a few others satisfy the conditions to that level; the rest stop at 1e-62 to
1e-71, which matches the refinement residuals in the file headers (gamma-scaled 1.9e-58 to 7e-74). So "80 digits"
are stored, but the agreement with an exact solution is at the level of the refinement, 1e-56 to 1e-78 [N]. This
is what the notes state (Section 1 table: "full residuals 2e-58 to 7e-74"); I list it so that nobody reads the 80
digits as 80 correct digits.

## 2. Tree-free check: local error as a power series in h

`rknchk.series_local_error`: for f(t, y) = sum_l W_l exp(U_l y + V_l t + Z_l) + t y_k y_(k+1)/3 in R^3 (4 exponential
terms, random coefficients, two seeds) and random t0, y0, y0', the stages, y1, y1' and the exact solution
y(t0 + h), y'(t0 + h) are computed as power series in h truncated after h^(p+2) (exact recursions for products and
exp; the exact solution from y'' = f by coefficient recursion), at 150 digits. Order p requires the coefficients
of h^0..h^p of both local errors to vanish. Results (`targets_out.txt`, `controls_out.txt`) [N]:

| method | max coeff h^0..h^p | coefficients of h^(p+1) (y, y'), two seeds |
|---|---|---|
| s10_p10_H_1_1250 | 2.8e-81 | (4.8e-8, 1.2e-7), (2.2e-7, 2.8e-7) |
| s10_p10_H_1_2883 | 3.9e-78 | (3.1e-8, 2.9e-8), (1.7e-7, 5.8e-8) |
| s10_p10_H_1_1659 | 7.4e-78 | (4.8e-9, 2.7e-9), (7.9e-9, 1.2e-8) |
| s10_p10_HR69_1_209 | 1.8e-76 | (1.2e-9, 1.0e-9), (2.0e-9, 1.7e-9) |
| s9_p9_full_91_483 | 3.9e-66 | (1.7e-8, 8.4e-9), (2.3e-8, 9.2e-9) |
| s9_p9_full_91_2315 | 1.2e-70 | (4.2e-8, 2.4e-8), (4.5e-8, 1.9e-8) |
| controls: RK4->RKN (p=4), Nystrom (p=5), Stepanov->RKN (p=10), Hairer 1982 refined (p=10) | 8e-152, 8e-152, 1e-149, 4.7e-78 | all nonzero (1e-3 to 1e-9) |
| negative: 2883 with a_53 + 1e-30 | 2.4e-32 | |

This check does not use trees, so it also tests that the tree list of Section 1 is complete for these methods: a
condition missing from the list and violated by a method would show up here (for generic f) [H: genericity of the
random f is assumed, not proved].

## 3. Structure (`targets_out.txt`, `extra_out.txt`) [N]

Tolerance for "zero": 1e-40 (all residuals are below 1e-56, all nonzero entries used below are above 1e-7).
- **Explicit**: every `a i j` line has j < i (asserted by the reader); 45 (s = 10) or 36 (s = 9) entries.
- **Stage count / no stage removable**: backward reachability from the nonzero weights (stage k is used if d_k or
  b_k is nonzero or a_ik is nonzero for a used stage i > k): all stages used in all 14 methods. Stage 2 has
  d_2 = b_2 = 0 and is used through a_i2 (in 1250: rows 3-10). Stage s has b_s = 0 (c_s = 1), d_s nonzero.
- **No two stages identical; not reducible**: coarsest partition of the stages with equal c and equal class sums
  of the A rows (S-reducibility in the sense of Hundsdorfer-Spijker, which includes identical stages): every class
  is a single stage (10/10, 9/9).
- **No FSAL saving**: stage s is not y1 (max |c_s - 1|, |a_sj - b_j| is 0.29 to 14), so s evaluations per step.
- **Nodes**: c_1 = 0 and c_s = 1 exactly as stored; |c_3 - 2 c_2| <= 2e-79; d_2 = 0 exactly; b = d(1 - c) to
  4e-77 and A 1 = c^2/2 to 4e-76 in all 14. The node lists of 483, 2315, 1250 and 2883 printed in the notes agree to
  the 8 digits printed. Simplifying assumptions of Section 3 for the (9, 9) methods: A c = c^3/6 and A c^2 = c^4/12
  (stages >= 3) to 2e-77, d A = d(1 - c)^2/2 to 2e-65 (483) and 4e-70 (2315): as stated.
- 1250: d_3 = 8.48e-7, b_10 = 0, max |a_ij| = 12.2 at (9, 4) (the notes: "row 9"), |c_6 - c_9| = 0 in the stored
  digits; c_3 = 1.528. 2883: distinct nodes, all in [0, 1], max |entry| 1.63, smallest node gap 0.003. 483: distinct
  nodes, max |entry| 1.83; 2315: distinct nodes, c_5 = -0.0065, max |entry| 5.4. As stated.
- Equal nodes: HR69 files (six): c_6 = c_9 (imposed); 1250: c_6 = c_9; 1659: c_5 = c_9 (|diff| 9e-74); 2033:
  c_5 = c_9 (4.5e-59); **2624: c_7 = c_9 (|diff| 1.8e-65), not c_6 = c_9** (c_6 = 0.8818, c_9 = 0.5472); 1639 and 2883:
  distinct.

## 4. Corrections and remarks for the notes

1. **Correction (Section 6, "c_9 = c_6: 1250, 2624")**: in `s10_p10_H_1_2624.txt` the unimposed equal pair is
   c_7 = c_9 (= 0.54721473), not c_6 = c_9 [N].
2. **Correction (Section 6, 1639 and 2883 "share c_2, c_3, c_4 to 12 digits")**: they agree to 2e-74, i.e. to the
   precision of the files, and the whole first four stages agree (A rows 2-4 to 1e-74); they differ from stage 5 on
   (c_5: 0.350 vs 0.118) [N]. Still unexplained [H].
3. Remark: the "80 digits" of the files are not all correct digits; the order conditions hold to 1e-62 to 1e-81
   (Section 1 table), as the file headers say.
4. Remark: Hairer 1982 counts 440 equations for order 10 [Q, abstract]; the count from HNW's definitions is 439 [X].
5. Quotation checked: Hairer 1982, p. 84: non-existence with his s = 10 is "very likely", and "it is an open question
   if there exists a tenth-order method with s = 11" [Q], where s - 1 is the number of evaluations per step (p. 83);
   so the open case is 10 evaluations, which is what the notes say.

## 5. Reproduce

Laptop, a few seconds each (mpmath 1.3.0, Python 3.13): `python3 run_checks.py count | controls | targets`,
`python3 extra_checks.py`, `python3 gscaled.py`. The workstation (cores 38, 39) was not used.
