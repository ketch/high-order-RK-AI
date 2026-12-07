# Check of `quadratic/construct/NOTES.md` (pipelines and joining)

Date: 2026-12-07. Labels: [P] proved here by hand; [X] computed exactly (modulo the prime P in `core.py` unless stated otherwise); [N] numerical; [Q] quoted.
Notation is that of the notes; LOWER is `quadratic/lower/NOTES.md`, checked in `../quadratic/CHECK.md`. "Linear order": order for y' = M(t)y, that is, the caterpillar conditions.

## Verdict

**Theorem 1, Theorem 2 and Corollary 3 are correct, and the tables are confirmed.** I found no error in the proofs. I rederived each step before comparing, and wrote my own code before reading `tools.py` (from the file formats and logs of the author I used `sequences.json` and the pairs (e,e') in `check_table.log`).

**The open point "z_s != 0" can be closed [P, below].** For suitable parameters all z_s are nonzero in the pipeline, for every k, and also after joining two pipelines. So N1(k) holds for ordinary tableaux, and
 **S(p) <= N1(e) + N1(e'), e+e'+2 = p, hence S(p) <= (2/3)p^{3/2} + O(p), for ordinary explicit Runge-Kutta methods, without a conjecture and without auxiliary stages.** This proof is by the checker and needs a second reader.

Points to correct or add in the notes:
1. *"What [X] proves"* is incomplete for the starting systems. See "Lifting". The missing computation is done here; the conclusion stands.
2. *Corollary 3(b), and "only m(k) matters" in Section 9:* two minima occur, m (with Az = Cz) and m' (without). The stage count is determined up to p/2 by m(q-1) + m'(q-1), not by m alone. Whether m' = m was not decided.
3. *Section 7:* the observation "classical order at least that of the method from which the first system was taken" holds in the six listed examples but not in general. My 22-stage method of linear order 12, whose first system comes from a method of order 11, has classical order 6 [N].
4. *Section 2:* the auxiliary stages in `check_pipeline.log` (k = 2, 4, 5, 7, 8, 9) come from a special choice of the extension of phi (zeros at free coordinates). With a generic extension none is needed [P, X].
5. *Section 8:* `glue_linear_test.py` also needs files of `../lower`.

## Step by step

| Step | Verdict | What was checked |
|---|---|---|
| Thm 1, fronts | correct [P] | r_i is nondecreasing, so i+r_i increases strictly; at most one i has i+r_i-1 = n. f_h = k. |
| Thm 1, psi_n p_{i-1} | correct [P] | Degrees: p_i f has degree n for f in P_i. At i-1 = f_{n-1} every functional on P_{f_{n-1}} is available. |
| Thm 1, psi_n p_i J | correct [P] | p(t)J = sum J^{1+u} p^{(u)}(t). For u <= n-i, n' = n-1-u >= i-1 >= 1. Layer n' starts at order f_{n'-1}+1 <= f_{n-1}+1 <= i-1, so the orders i-1..n' are all there, with monic polynomials of degrees 0..n'-i+1. |
| Thm 1, Lemma 3 for all layers | correct [P] | When the front moves to i, n = i+r_i-1 and T(n-i+1) = T(r_i) >= i. Lemma 3 is used with psi_n on P_n, D = i. The map nu -> (psi_n(t^d)), d = 0..n, is onto and diagonal up to a shift of the index, so a proper algebraic subset pulls back to one. Finitely many conditions. |
| Thm 1, count | correct [P], [X] | Order i <= k occurs in the layers i..i+r_i-1. N1 = 2, 5, 7, 12, 15, 18, 25, 29, 33, 37 for k = 1..10. R^3/3 with R = sqrt(2k) gives 0.943 k^{3/2}. |
| Thm 2, phi and y | correct [P] | phi is any linear extension of E_e -> P_e. <u^,q> is a functional of u^ in P_{e'} for q of any degree, so y(q) exists for deg q = e+1 as well; y is made linear by fixing the rows for the coefficients. The reflection exchanges t and 1-t and turns J into J*, the adjoint of J for <f,g>. |
| Thm 2, (a), (b), total order | correct [P] | (a) uses L^phi(x) = phi(L1 x) on E_{e-1}. (b) uses (1) for abs(u') <= e'. Split after the first e'+1 letters: e + (e'+1) = order - 1. |
| Thm 2, A'z' = C'z' | correct [P] | Also for e = 0: both second components are y(t - phi(c)). |
| Thm 2, scaling and diagonal C | correct [P] | Words are homogeneous, w^ = const*t^abs(w), so (hA,hC) is admissible. W exists because the diagonal blocks are diagonal without a common entry. The change of coordinates is block lower triangular with unit blocks, so A stays strictly lower triangular. Repeated nodes inside a part are allowed. |
| z_s = 0 and repairs | correct [P], [X] | If e_s is in F_{e'}, then y(q)_s = 0 and row s of R is 0. Adding x_q to x_s for an earlier stage with the same node commutes with C. If c_s equals a node of the first part, row s of W has a free entry, which gives z_s != 0 directly. |
| Cor. 3(a) | correct [P] | For systems (A,C,z,b) with Az = Cz. m(e) is reached by a system with dim E_e stages (compression). Ordinary tableaux: if no unit column lies in F_{e'} of the second system (proved below), or after a repair. |
| Cor. 3(b) | correct [P], with point 2 | Lower: E_q and Fh_{q-1} are orthogonal (q + q-1 = p-1). The columns form a system with Az = Cz, so dim E_q >= m(q). The rows, reflected, form a system without it, so dim Eh_{q-1} >= m'(q-1), and dim Fh = dim Eh - q. Upper: Theorem 2 with the second system free of Az = Cz. m(q) > m(q-1), because E_q contains a column with polynomial t^q. Uniqueness at degree q needs c_1 = 0, z_1 != 0; if z_1 = 0 the first stage can be deleted. The class is (A,C,z,b) with Az = Cz and zeros allowed in z; for ordinary tableaux the lower bound holds, the upper one only subject to z. |
| Cor. 3(c) | correct [P] | 2 * 0.943 * (p/2)^{3/2} = (2/3)p^{3/2}. Now also for ordinary tableaux. |
| Two Euler extrapolations | correct [P], [X] | 2(1+q(q-1)/2) = (p^2-2p+8)/4. Built for p = 4..14: exactly this count and order, no repair. This is the count of He and Huang; their text was not read. |
| Tables | correct [X] | Below. No entry is below the lower bounds in `stage_bounds.md`. |

## z_s != 0 [P]

*One layer.* In layer n let f = f_{n-1}, x_u the nodes, w = n-f, psi = psi_n, and let rho be the row of order f for psi*prod(t-x_v) that is used at the first stage. Solving r_i z = psi(p_i) for the z's (divided differences) gives
 z_u prod_{v<u}(x_u-x_v) = psi(s_u) - rho(C-x_u)^{-1}z, s_u = product of (t-x_v) over v != u. (2)
Here rho may be changed by any *null row*: a row eps with eps*x = 0 on E_f. The theorem does not depend on this choice.

*Case 1: a null row eps != 0 exists.* Then eps(C-x)^{-1}z is not the zero function of x, since the nodes are distinct and the old z_v are nonzero. With rho + theta*eps, generic theta and nodes, all z_u are nonzero.

*Case 2: none exists.* For f >= 1 the rows delta_1 and r_{n',i'} with i' >= f are independent, have order f, and number at least 1+T(r_f), and more if n > f+r_f. Without null rows there are at most f+1. So f = T(R) and n = f+R. (f = 0, n = 1: z = psi(t)/x.) Let beta, alpha be the rows for psi*s and psi*s*t on P_f. The right side of (2) equals -sum_v (alpha-beta C)_v z_v/(c_v-x_u). So it suffices that alpha != beta C for one s of degree < w; since alpha - beta C is linear in s, it is then nonzero for generic nodes. Take s = 1.
 For R = 1 a direct computation gives alpha - beta C != 0 if psi(t^2) != x_1 psi(t).
 Let R >= 2, and let R_f be the span of delta_1 and the r_{n',i'}, i' >= f. Write beta in this basis, with the coefficients kappa_{n'} at r_{n',f}. From r_{n',i'}C = x r_{n',i'} + r_{n',i'-1}, beta C = alpha requires
 kappa_{n-1} rho_{n-1} + sum over n' < n-1 of kappa_{n'} r_{n',f-1} in R_f. (3)
 (Only layer n-1 begins with order f.) Not all kappa vanish: otherwise psi would be, on P_f, a combination of f(0) and the T(R-1) functionals psi J^l q, l >= 1, l+deg q <= R-1, and since T(R-1)+1 <= f this is excluded for generic nu by the determinant of Lemma 3. If kappa_{n-1} = 0, (3) fails because the r_{n',f-1} are independent modulo R_f. If kappa_{n-1} != 0: before layer n-1 there are f+1 independent rows of order f-1 (delta_1 and i' >= f-1), so a nonzero combination eps of them is a null row of order f-1. It is not in R_f, by Lemma 3 for the T(R-1) <= f-1 functionals with i' >= f. The kappa do not depend on the multiple theta of eps in rho_{n-1}, so (3) holds for at most one theta. QED

*No unit column lies in F_k.* Claim: after layer n, for each stage v some row of order f_n is nonzero at v. For v = 1 take delta_1. The row r_{n',n'} is nonzero at all stages of layer n'. So only the case f_n = f+1, v in a layer <= f, is left. If some rho_{n'}, f < n' < n, is nonzero at v, take r_{n',n'}. Otherwise, if a null row of order f is nonzero at v, use it in rho_n. Otherwise e_v is in E_f, with a polynomial g != 0 by induction, g(0) = 0, and psi_n J^l q(g) = 0 for l >= 1, l+deg q <= r-1, r = n-f = r_{f+1}. If also psi_n(qg) = 0 for all deg q <= r-1, then g = 0 by Lemma 3, since T(r) >= f+1. So psi_n(g prod(t-x_v)), the entry of rho_n at v, is nonzero for generic nodes. QED

*Joining.* With phi scaled by h1 = h, X the node of a stage s of the second part and c_v the nodes of the first system,
 z_s = y_s(1 + (t-X) sum_v phi_h(e_v)/(X - h c_v)) -> X^{-e-1} y_s(t^{e+1}) as h -> 0,
because sum_v phi_h(e_v)/(X-hc_v) tends to the sum of t^j/X^{j+1} over j <= e. y_s(t^{e+1}) = sum_d (nonzero number) h2^{-d} (B_d)_s, where B_d are the coefficient rows of the second system. If e_s is not in F_{e'}, the B_d can be chosen not all zero at s. **So for generic h1, h2 and extensions, z_s = 0 exactly for the stages with e_s in F_{e'}.** With the previous paragraph, two pipelines give an ordinary tableau with N1(e)+N1(e') stages.

Tests [X]: `zproof.py` (formula (2) at every stage, the list of cases without null rows, both conclusions; k = 1..10, 12, 15), `zcheck.py` (zeros of z = unit columns in F for seven joins; the limit, by interpolation in h), `pipeline.py` (below).

## Lifting from a prime to characteristic 0

A matrix that passes the rank test modulo P need not be the reduction of an admissible one: ranks can only drop modulo P, and the rank of the stacked columns can drop too. The tables follow from the *construction*, as the notes say. What must be invertible (a unit at P):
- the differences c_v - x used in Lemma 1, the differences of nodes of the two parts, the integers up to the degrees used, h1, h2;
- a maximal minor of the functionals at each step of the front (these rows then exist in characteristic 0 with the same reduction);
- the z_s. Relations psi J = sum psi' q are lifted by choosing integer lifts of psi', q and psi(1).

*Starting systems.* Their coefficients lie in Q (Butcher), Q(sqrt21) (Cooper-Verner) and a field of degree 8 generated by sqrt3, sqrt7, alpha, with alpha^2 = (7+2 sqrt7)/21 (Stepanov). P has roots of these equations in F_P, so reduction is a ring homomorphism from the P-integral elements of the field at a prime ideal of degree 1, and all parameters added later can be integers. The fields have real embeddings, so the result is over the reals.
In addition, *the pivots and the rows of order higher than e of the starting system are used*. Modulo P the space of rows of a given order can be larger than in characteristic 0. So one needs rank X_j and rank (X_j stacked on H_j) in characteristic 0 equal to those modulo P. This is not in the notes. `lift_bases.py` computes both ranks exactly over the number fields: **equal for butcher@3, cv@4, cv@5, stepanov@5, @6, @7, @8**, up to the degree where only f(0) is left (dim Lambda_j = 1). So all entries are covered. For p >= 22 only Butcher's rational method is used.

## Tests

One core, each run under one minute. Run in this directory.

| Command | Result |
|---|---|
| `python3 pipeline.py 1 2 ... 10 15 21 28` | [X] Theorem 1 with N1(k) stages: admissible at k, not at k+1, z != 0, distinct nodes. Joined with itself: with generic extensions an ordinary tableau with 2 N1(k) stages and order exactly 2k+2 in all cases. |
| `python3 systems.py 0 29` | [X] All systems of `sequences.json` up to k = 29, with my own layers: stages = dim E_k = file entry (1, 2, 4, 6, 9, 12, 15, 20, 26, 31, 36 for k = 0..10), admissible at k, not at k+1. |
| `python3 table.py 4 5 ... 36 38 40 50 60` (in several runs) | [X] All these orders: stage count as in the table, order exactly p, closure test with A and b only. For p <= 12 also every word separately (4095 conditions at p = 12 hold; all 4096 of length 12 fail). No auxiliary stage. |
| `python3 lift_bases.py butcher@3 cv@4 cv@5 stepanov@5`; `EXTRA=5 python3 lift_bases.py stepanov@6 stepanov@7 stepanov@8` | [X, over the number fields] Ranks above. |
| `python3 zproof.py 1 2 ... 10 12 15`, `python3 zcheck.py` | [X] Above; Euler; counts; lower bounds. |
| `python3 trees.py 2 3 4 5 8 10` | [X] Classical orders of the joined methods: 4, 6, 6, 8, at least 9, 6, as in Section 7, for two sets of random parameters each. The numbers of violated conditions agree with the author's log. |
| `python3 order12.py` | [N] Next section. |

The author's scripts, run in a copy, reproduce the stored logs: `bases`, `test_small`, `check_table`, `words_test`, `glue_linear_test`, `join_numeric`, `ranks_numeric` (same numbers), `known_constructions`, `nonlinear_test`, `count_table`, `check_pipeline`, and `check_family 1 20`. `layers_opt.py` and `repair_sequences.py` were not run.

### The 22-stage example at order 12 [N]

Input: only `search/solutions/s17_p11_zhang_rkresearch.txt`, which is in the repository (35 digits, from an AI-generated external source; the exact definition of the method is not in the repository). 60-digit arithmetic, own code.
- dim E_5 = 11: smallest accepted relative pivot 2e-3, largest rejected 2e-33. Unit columns in F_5 at stages 2, 3, 6. Two nodes need a coincidence with the first part; h1, h2 are fixed by this.
- Among the possible coincidences I took the one with the smallest coefficients: h1 = h2 = 1.5529623. **22 stages, max abs(a_ij) = 53.7, max abs(b_i) = 1.0**, nodes in [-0.24, 1.24]. The notes report 7.7e6 and 5.8e3 for another choice, which I reproduced with the author's script. All 4095 conditions hold with residuals below 3e-37; abs(w) = 12 fails by 5e-5.
- One step for the noncommuting system of `../quadratic/numeric.py`: error 8.5e-30 at h = 2^-7, exponents 13.40, 13.38, 13.25, 13.14, 13.07, tending to 13 = p+1.
- Classical order 6: the conditions of orders 5 and 6 hold to 1e-35, at order 7 noncaterpillar conditions fail by 4e-5.
- It remains numerical. An exact statement needs dim E_5 = 11 exactly for the exact 17-stage method. Orthogonality to the rows Fh_5 (numerical dimension 5) gives only dim E_5 <= 12.

### Section 7

The classical orders are right (all six rows). The wording separates observation, argument and conjecture and claims no theorem; only point 3 of the verdict should be added. That order 4 is always reached needs no test: all trees with at most four vertices are caterpillars.

## Simplifications for a paper

- State Theorem 1 for k = T(R) only: 1 + R(R+1)(2R+1)/6 + R(R-1)/2 stages. Other k cost O(k) more. It replaces the theorem of LOWER, whose Lemmas 1 and 3 are still needed; Lemmas 2 and 2a are not.
- Use p(t)J = sum J^{1+u}p^{(u)}(t), and choose nu(t^d) = eps^{d^2}, so that all conditions on nu are nonzero polynomials in one variable.
- Theorem 2 is independent of the pipeline and short. I would state it first, for systems (A,C,z), with the limit h1 -> 0 as the proof that z_s != 0. With two Euler extrapolations it already gives (p^2-2p+8)/4.
- If the paper allows schemes Y_s = z_s y_0 + h sum a_sj M(t_j)Y_j, which cost the same for linear problems, the whole discussion of z can be put in a remark.

## Not checked

- Optimality of the sequences (Section 3) and the heuristic count there; the variant with the constant 2.28.
- Section 6 beyond Euler extrapolation (the midpoint results were only reproduced with the author's script; the statements on Adams formulas are arguments, as labeled).
- Orders 37, 39, 41-49 and 51-59 of the table with my own code (author's script only).
- The lower bounds quoted from `short_proofs.tex` and `superlinear/PROOF.md`; He and Huang's paper; the literature.
- Whether m' = m. No Lean formalization.
