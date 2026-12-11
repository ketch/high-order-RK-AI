# Check of `realization/effective_order/NOTES2.md` (checker B, 2026-12-11)

Independent checker B. I wrote my own verifier from the definition (`effo.py`) before reading any of the
author's code; I read `eff2/gen_gform.py` only afterwards, for item 4. Labels: [P] proved, [X] exact,
[M] modulo a prime, [N] numerical, [H] hypothesis.

**Verdict: holds with corrections.** Every checked claim holds. The corrections are: one status statement is
out of date (the (7, 7) D(1) msolve run is dead, item 4), two descriptive numbers in Section 1.3 are wrong,
one phrase in the proof of 3.2 is imprecise, and one conclusion of 3.2 is stronger than what was shown. None of
them changes a bound.

Notation: trees t, |t| = number of vertices, o = one-vertex tree, [v] = new root with the single child v,
v∘o = v with a new leaf at its root, Γ^j(v) = [[...[v]...]] (j nested brackets), gamma(t) = density,
e(t) = 1/gamma(t) = exact flow, alpha(t) = b^T Phi(t) = character of the method, chi*psi = "chi first,
then psi" (forest gets chi, trunk gets psi). Effective order p means (alpha*beta)(t) = (beta*e)(t) for |t| <= p,
with beta(o) = 0. The brief's form beta' alpha beta'^-1 = e (other order convention) is the same condition with
beta' = beta^-1, so a beta exists in one form exactly when one exists in the other.
H_m = {chi : delta_chi(v) = chi([v]) + chi(v∘o) - chi(o)chi(v) = 0 for |v| <= m}.
"Caterpillar" = tree in which every vertex has at most one non-leaf child (the trees that matter for linear problems).

## Files (all in this folder; workstation copy `~/rk_chk_eff_b/`)

- `effo.py`: trees, admissible cuts, the product, RK characters, and an order-by-order solver for beta. At order n
  the equations are affine in beta on order n-1, with an integer matrix L_n built from the cut enumeration. A
  nonsingular block of T_{n-1} rows is chosen exactly (modulo 2^61-1), beta is solved on it in mpmath (100 digits),
  and then the full residual is recomputed without linearizing. The rows outside the block are the consistency
  test. Tested on Butcher's 1969 (5, 5) method: effective order exactly 5, with beta on order 4 = +-1/480, +-1/960
  (as in NOTES.md). Also tested on alpha = beta0*e*beta0^-1 for a random rational beta0: residual 1e-45 through
  order 8, and beta0 recovered.
- `verify_methods.py`, `list54.txt`, `verify54.log`: item 1.
- `gen_subst.py`, `gen_subst.log`: items 2 and 4. This uses an unmodified copy of the author's generator; I
  checked that the md5 sums of `trees.py`, `eff2/gen_gform.py` and `lower7/gen_ms.py` match on the repository
  and the workstation.
- `chain_check.py`, `chain_check.log`: item 3, in exact rational arithmetic.
- `t5_examples.py`, `t5_examples.log`: item 3, the consequence for Butcher's Theorem 324B.

Jobs: core 9 only, one process at a time, `ulimit -v` 4-6 GB, resident memory under 1 GB. PIDs: 787305, 792172,
794767, 804693 (crashed at once with a scipy argument error, rerun as 807330), 807330. All finished. Running all
four scripts takes about 3 minutes of CPU time in total.

## 1. The 54 new methods (NOTES2 1.3, 1.4)

`verify54.log`, at 100 digits. Methods named `*cat*` were checked on caterpillars only; all others on all trees.

- **Effective order exactly 9 for all 54 [N].** max |gamma(t) R(t)| over |t| <= 9 is at most 2.1e-90. At order 10,
  the rows outside the solved block have residual between 0.060 (`s13_p9_eff_c3k3_p9s13_br7_1`) and 52.1
  (`s12_p9_eff_c3k3_p9s12_br3_1`); NOTES2 gives 0.06 and 52. My beta agrees with the beta stored in each file
  to 5e-95, on orders 2..8.
- **D(1) and c_s = 1 hold for all 54 [N].** max_j |(b^T A)_j - b_j (1 - c_j)| <= 1.6e-93,
  |c_s - 1| <= 2e-94, and |sum b - 1| <= 5e-100.
- **Linear-problem methods.** All 11 have effective order exactly 9 on caterpillars. On all trees each of them has
  effective order exactly 4 (residual at order 5 between 3e-5 and 14), so they count only for S_eff^lin, the
  least number of stages for linear problems.
- **The (9, 11) method `s11_p9_eff_vpcat_p9s11r20_1.txt` [N].** On caterpillars: residual 2.65e-95 through order 9
  and 0.379 at order 10; D(1) to 7e-101; c_11 = 1; classical order 4 (on caterpillars); max |a_ij|, |b_i| = 9.82;
  min |b_i| = 0.058. The nodes are those listed in NOTES2, all distinct, with smallest gap 0.00648 (stages 3 and 6).
  **So S_eff^lin(9) <= 11 is confirmed [N].** The count it is compared with in 1.4 is also correct:
  11*10/2 - 1 = 54 parameters in the D(1) form against 2^(9-3) = 64 conditions in H.
- **Node gaps.**
  - `s12_p9_eff_d1cat_p9s12r20_1`: c_10 = c_11 = 0.75157, gap 1.9e-94, rows differing by 14.8. This confirms that
    the nodes are equal but the rows are not.
  - 16 other methods have a smallest gap below 1e-3, as stated. In `s12_p9_eff_c3k4_p9s12_ar2_1`, c_2, c_3,
    c_4 = 0.05134, 0.05139, 0.05137.
  - **Correction (1.3):** across methods, the smallest gap ranges from 2.4e-5 to **3.1e-2**, not 1.3e-2:
    `s12_p9_eff_d1cat_p9s12r23_1` has 0.0307 and `s13_p9_eff_d1_p9s13_cr13_1` has 0.0236. The author's own log
    `check_new_p9_methods.log` gives the same values.
  - **Correction (1.3):** "mostly c_2 of order 1e-4" does not hold. Of the 16 methods, 5 have their closest pair
    at stages (1, 2), 2 at stages (1, 6), and the other 9 at interior pairs such as (3, 4), (8, 10) or (10, 11).

## 2. The g-form (NOTES2 3.1)

**Equivalence [P].** Let G_p be the group of characters cut off at order p. It is a group because the product at a
tree t uses only trees of order <= |t|, so cutting off at order p is a homomorphism. Let g = beta^-1; then
g(o) = -beta(o) = 0. In G_p, multiply alpha*beta = beta*e on the left by g, using g*beta = 1:
g*alpha*beta = e. Multiply on the right by g: g*alpha = e*g. Each step can be reversed (multiply on the right
by beta, then on the left by beta), so the two conditions are equivalent through order p.

Expanding by cuts:
- (g*alpha)(t) = g(t) + sum over root-keeping cuts of m g(F) alpha(R). This is linear in alpha, hence linear
  in b.
- (e*g)(t) = e(t) + sum of m e(F) g(R).
- g(t) occurs once on each side and cancels.
- In g*alpha, every forest that contains o gives 0. So the unknowns are g on orders 2..p-1, as stated.

In the D(1) case, alpha is in H. By Theorem 3 of NOTES.md, beta is then in H_{p-2}, and by Corollary 2 so is
g = beta^-1. Checked numerically: for all 54 methods (all D(1)), beta and g satisfy delta = 0 for |v| <= 7 to
5e-95, and g*alpha = e*g through order 9 to 2.1e-90.

**Count of 19 g-unknowns at p = 7 [P, and checked].**
- Orders 2..6 contain 1 + 2 + 4 + 9 + 20 = 36 trees.
- The relations g([v]) = -g(v∘o) for |v| <= 5 number T_1 + ... + T_5 = 17. They are independent: for |v| >= 2
  each relation is the only one that contains the single-child tree [v]. For v = o, the relation reads
  2 g([o]) = 0.
- So 36 - 17 = 19 unknowns remain. These are the values on the trees of orders 3..6 whose root has at least two
  children: 1 + 2 + 5 + 11 = 19.
- The job's input `s7p7d1.ms` has exactly 19 g-variables, g0..g18, among its 46 variables. The 46 are c_2..c_6 (5),
  a_ij with j >= 2 (15), b (7) and g (19).

## 3. Chain trees (NOTES2 3.2)

**Exact check for p <= 9, m = 1..8 [X]** (`chain_check.log`):
- T_m (cut off at order 9) is closed under cuts.
- For every order n > m, the tall-tree row of L_n restricted to T_m is zero, and the other rows are independent.
  So exactly one condition remains per order: the tall-tree (stability) condition.
- The table of 3.2 is reproduced exactly: 49/116/287 for all trees, 33/65/129 for caterpillars, and for
  T_3..T_6: 7/8/9, 8/9/10, 12/13/14, 22/23/24. The per-order counts are 1, 1, 1, 2, 5, 11, 28, 67, 171 for all
  trees.

**The full statement [P for p <= 9].** On T_m, effective order p is equivalent to (a) the effective-order
conditions on all trees of order <= m together with (b) R(z) = e^z + O(z^(p+1)). The argument:
- At each order n > m, the non-tall rows can be solved for beta, because they are independent.
- The tall trees form a quotient in which the product is multiplication of power series, which commutes. On it,
  R_alpha R_beta = R_beta R_e is the same as R_alpha = R_e, where R_chi denotes the power series sum_k chi(tall_k) z^k.

Generic test, in exact arithmetic: take alpha = beta0*e*beta0^-1 and change its values at random on every
non-tall tree of order > m. The T_m system is then solvable through order 9 for every m and both trials. If a tall
value of order m+1 is changed as well, the system fails at exactly that order.

Note on the brief. "Nothing beyond classical order m" should read "nothing beyond the effective-order conditions
through order m". Classical order m is sufficient, but it is not necessary. NOTES2 states this correctly.

**Correction (wording of the proof).** "Taking v not a tall tree (each non-tall tree of T_m has a unique such
representation)" is not right as stated: Γ^2([o,o]) = Γ^1([[o,o]]), and both v's are non-tall. The
representation is unique if v is taken with root degree different from 1 (that is, j maximal). With that choice,
the argument holds:
- in the row of Γ^j(v), the diagonal entry is -1, at Γ^(j-1)(v);
- every leaf-removal entry lies at Γ^j(v minus a leaf), whose maximal chain depth is at least j;
- ordering the columns by chain depth makes the block triangular.

**Correction (strength of the conclusion about Butcher's Theorem 324B).** I checked the quoted proof in the book
(`literature/`, Theorem 324B). It uses b^T A^(p-4) X and b^T A^(p-5) X for stage vectors X of trees of order <= 5,
that is, trees Γ^j(v) with |v| <= 5, inside T_5. The claim of 3.2 shows that conditions on T_5 amount to
effective order 5 plus the stability function. "So the argument gives nothing for effective order at any p" also
needs a p-stage method with effective order 5 and R = e^z + O(z^(p+1)). For p = 5 and 6, the known (5, 5) and
(6, 6) methods provide one. I constructed such methods for **p = s = 7, 8 and 9 [N]** (`t5_examples.log`). Each
has classical order 5 and b^T A^(k-1) 1 = 1/k! for k <= p (residual below 2e-60, coefficients below 2), and it
satisfies the whole T_5 system through order p (residual below 8e-60). Its effective order on all trees is exactly 5.
So the conclusion holds for p <= 9 [N]. For p >= 10 it is expected but not shown [H].

## 4. The msolve job (NOTES2 3.1, Section 6)

**Status: the (7, 7) D(1) run is no longer running.** PID 710737 was killed by the OOM killer at the 32 GB
resident cap of its systemd scope:
- time: 2026-12-11 05:48:33 +03, after 35 min 21 s of CPU time;
- resident memory at the kill: 8,361,509 pages, about 32 GB;
- sources: kernel log, and `journalctl --user` for `run-rd79840fcebf740cd8e139ff967caf581.scope`, "Failed with
  result 'oom-kill'";
- `out_s7p7d1.txt` and `log_s7p7d1.txt` are empty. The kill took the whole scope, so `runms.sh` never wrote its
  exit line.

So NOTES2 Section 6 ("still running") is out of date, and **the run produced no result**. Under the project rules it
goes on the list of jobs to rerun with a larger memory cap (`FUTURE_TASKS.md`). At 06:27 +03 both controls were
still running, with no output:
- (5, 5) D(1), PID 710736: 74 min, 5.4 GB;
- (6, 6) D(1) with 3 slices, PID 710731: 74 min, 27.9 GB, close to its 32 GB cap.

I did not touch these processes. Observation for the supervisor:
- 710736 is pinned to CPU 25, although `pids_eff2.txt` records core 23 for it.
- The author's session used cores 27, 29, 30 and 39, which are on my list of another user's cores. This list may
  postdate the author's session.

**The input encodes the intended system [X, and N by substitution].**
- Regenerating with the author's generator, `gen_gform.py 7 7 d1 stab`, gives a file byte-identical to the job's
  `s7p7d1.ms` (same md5): 46 variables, 98 equations, degree 7, 136 terms at most.
- The 98 equations are: the 85 tree conditions of orders <= 7, 6 D(1) equations (the one for j = 7 vanishes
  identically) and 7 stability equations. The sizes quoted in 3.1 include the stability equations; NOTES2 does not
  say so.
- Built over QQ instead of GF(P) and reduced modulo P = 2147483629, the system equals the parsed file polynomial
  by polynomial. All coefficients have numerator and denominator <= 5040, well below 2^31, so the msolve
  coefficient bug does not apply.
- Substitution (`gen_subst.log`): the generator's equations, built over QQ and evaluated at known methods with
  g = beta^-1 from **my** solver, vanish:

  | case | equations | max residual |
  |---|---|---|
  | (s, p) = (6, 6), general | 43 | <= 5e-94 for all 8 (6, 6) files |
  | (6, 6), d1 | 48 | <= 4e-94 for files 1, 2, 6, 8 (the D(1) ones) |
  | (8, 7), d1 and general | 99 and 92 | <= 1.4e-90 for all three (7, 8) methods |
  | (7, 7), d1 lin | 77 | <= 3e-100 for three linear (7, 7) methods |

  The (8, 7) d1 system has 19 g-unknowns, as at (7, 7).
- Negative controls:
  - the d1 system does not vanish at the non-D(1) (6, 6) files 3, 4, 5, 7 (relative residual 0.08-0.99);
  - changing a_(s,s-1) by 1e-3 gives residuals of 7e-3 at (6, 6) and 2e-3 at (7, 8).
- The (7, 7) system itself cannot be tested by substitution, since no (7, 7) method is known. It comes from the same
  code with s = p = 7, and the substitution tests run through every option it uses (d1 and stab).

**Is c_7 = 1 a restriction? [P]** For an explicit method, the D(1) equation for column s reads b_s (c_s - 1) = 0.
If b_s = 0, stage s is unused, so the stability function has degree at most s - 1 < p. That contradicts effective
order p, because effective order p gives R(z) = e^z + O(z^(p+1)). So at s = p, D(1) forces c_s = 1, and fixing
c_7 = 1 loses no D(1) solution. No other nondegeneracy condition is imposed. A result [1] would therefore mean
"no D(1) method with s = p = 7, modulo P" [M], with the caveats NOTES2 already gives: the controls, a second prime,
and certification over Q.

## Summary of problems

1. The (7, 7) D(1) msolve run was OOM-killed at its 32 GB cap at 05:48 +03 and gave no result. NOTES2 Section 6
   still describes it as running. It needs a rerun with a higher cap (add to `FUTURE_TASKS.md`). The (6, 6) control
   is at 27.9 GB of its 32 GB.
2. NOTES2 1.3: the range of smallest node gaps is 2.4e-5 to 3.1e-2, not 1.3e-2. "Mostly c_2 of order 1e-4" is wrong:
   5 of the 16 methods have their closest pair at stages (1, 2).
3. NOTES2 3.2, proof: the uniqueness of the representation Γ^j(v) needs v with root degree different from 1, not
   just v not tall. The result is unaffected and is confirmed exactly for p <= 9.
4. NOTES2 3.2: "gives nothing for effective order at any p" needs p-stage methods with effective order 5 and the
   exponential stability function. I supplied these for p = 7, 8, 9 [N]; for p >= 10 the statement is [H].
5. NOTES2 3.1: the system sizes include the stability equations (minor).

Confirmed: the 54 methods (effective order exactly 9, D(1), c_s = 1, node data except item 2); S_eff^lin(9) <= 11 [N];
the g-form, its linearity in b, and the 19 unknowns [P]; the chain-tree claim and its table [X, p <= 9]; the encoding
of the msolve input.
