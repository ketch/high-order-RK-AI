# S_eff(6) = 6: an explicit 6-stage method of effective order 6 exists (proof by a Krawczyk test)

Research agent for the realization supervisor, 2026-12-11. **Checked twice** (`../../checks/seff6_a/`: holds with corrections; `../../checks/seff6_b/`: holds, own Krawczyk test in two formulations and with other fixed coordinates; corrections applied and marked [corrected, check A/B]).
Labels: [P] proved here by hand (argument given); [X] exact computation (rational or symbolic arithmetic);
[I] interval (ball) arithmetic, FLINT arb through `../../checks/orders20_23_exact/ballc.py`; [N] numerical;
[Q] quoted (location given); [H] heuristic or judgment.

## 0. Results

1. **S_eff(6) = 6** [P + I + Q]. There is an explicit 6-stage Runge-Kutta method with real coefficients and effective
   order (at least) 6. With the lower bound S_eff(p) >= p ([Q] `../../connections/NOTES.md`, Proposition 2, checked
   twice, FINDINGS 171) this gives S_eff(6) = 6. Two such methods are certified, near the numerical methods
   `../methods/s6_p6_eff_p6test_2.txt` and `_8.txt` (FINDINGS 171 had them as [N]).
2. **Linear problems, p = 7: S_eff^lin(7) = 7** [P + I]: a 7-stage method of effective order 7 for linear problems
   y' = M(t) y (conditions on caterpillar trees only) exists, near `../methods/s7_p7_eff_cat_p7s7C_11.txt`.
   The lower bound S_eff^lin(p) >= p is the stability-function argument (Section 2.5).
3. **Linear problems, p = 8: S_eff^lin(8) <= 9** [P + I] (bonus; was [N]): near `../methods/s9_p8_eff_cat_p8s9D_3.txt`.
4. **Not done: the 11-stage method of effective order 9 for linear problems** (FINDINGS 175). In the formulation used
   here its system is overdetermined (139 equations, 129 unknowns) and the Jacobian at the stored method has rank 128
   [N, 60-digit SVD: smallest singular value 2.3e-61, next 6.1e-11], so 11 equations are locally dependent for a
   reason I have not identified; a Krawczyk proof needs a lemma that explains them (Section 6).

All four certified methods have classical order 3, D(1) (b^T A = b^T (I - C)), c_s = 1, and all weights b_i nonzero.
Each certificate runs in under 2 seconds on the laptop; everything (tests, certificates, checks) in about 25 seconds
(`run.sh`).

## 1. Definitions and conventions

- Trees: t = [t_1, ..., t_k] (root with subtrees t_i), • = one-vertex tree, |t| = number of vertices, gamma(t) the
  density, T_n the number of trees with n vertices (1, 1, 2, 4, 9, 20, 48, 115). v∘• = v with a new leaf at its root;
  [v] = a new root with the single child v. The *root degree* of t is its number of children.
- Characters: maps a from trees to R, a(empty) = 1; B-series B(a, y) = y + sum_t h^|t| a(t) F(t)(y)/sigma(t).
  An RK method (A, b) has a(t) = b^T Phi(t) with Phi(•) = 1 (vector of ones), Phi([t_1..t_k]) = prod_i A Phi(t_i)
  (componentwise). Exact flow: e(t) = 1/gamma(t).
- Product, "a first, then b": B(b, B(a, y)) = B(a·b, y) with

      (a·b)(t) = sum over vertex sets S of t that contain the root and are closed under taking parents (and S = empty)
                 of  b(t|S) * prod over the subtrees C hanging off S of a(C)                                     (1)

  (S empty gives a(t); S = all vertices gives b(t)). This is Butcher and Sanz-Serna (1996), eq. (13), with their
  "cd" = our d·c [Q, p. 107; I checked (1) against their explicit formulas (9)-(12) and (15)]. Tested [X] against the
  composition of RK tableaux (Section 4, item 1).
- **Effective order** [Q, Butcher and Sanz-Serna 1996, Appl. Numer. Math. 22, 103-111, eqs. (7), (8), (14),
  `literature/s0168-9274%2896%2900028-1.pdf`]: a method with character alpha has effective order >= p if there is a
  character d (the processor, a B-series) with B(alpha, B(d, y)) = B(d, B(e, y)) + O(h^(p+1)), i.e.

      E(t) := (d·alpha)(t) - (e·d)(t) = 0     for all trees t with |t| <= p.                                    (2)

  Equivalently alpha = d^(-1)·e·d through order p, i.e. alpha is conjugate to the exact flow in the truncated Butcher
  group (Butcher 2016, Subsection 388 [Q, via `../LITERATURE.md`]). The project's convention (`../NOTES.md`:
  alpha*beta = beta*e, alpha first) is (2) with beta = d^(-1). Remark [H, not used]: Butcher (1969) asks for d to be
  an RK method; I did not check that the real character d found here is realized by an RK tableau.
- **Linear problems**: the same with all trees replaced by *caterpillars* (every vertex has at most one non-leaf
  child), the trees whose elementary differentials survive for y' = M(t) y written autonomously ([Q] FINDINGS 14,
  34; `../NOTES.md` Section 3.2). Parent-closed restrictions and hanging subtrees of a caterpillar are caterpillars,
  so (1) restricted to caterpillars only involves caterpillars [P], and (2) on caterpillars is well defined.
  S_eff^lin(p) := least number of stages of an explicit method with effective order p in this sense.
- d(•) = 0 is used throughout (allowed for existence; it is also no restriction: if d works, so does d·e_theta with
  e_theta(t) = theta^|t|/gamma(t), since e_theta·e = e·e_theta, Section 4 item 2, and (d·e_theta)(•) = d(•) + theta). [corrected, checks A and B: the shifted processor is e_theta·d (e_theta first), not d·e_theta; with d·e_theta 3 of the 8 conditions through order 4 fail in an exact example (A), and max|E| is 0.036 instead of 1e-121 at the m66_2 zero with theta = 0.3 (B); this agrees with Butcher and Sanz-Serna 1996, p. 109. The remark is not used in the proof.]
- E(t) with |t| = n does not involve d on trees of order n [P: in (1), a tree of order n appears as a factor only for
  S = empty in d·alpha (giving d(t)) and S = all in e·d (giving d(t)); they cancel. Also [X], Section 4 item 7].

## 2. The proof

### 2.1 The subgroup H

For a character chi and a tree v let delta_chi(v) = chi([v]) + chi(v∘•) - chi(•) chi(v), and let H_m be the set of
characters with delta_chi(v) = 0 for |v| <= m (relations among values on trees of order <= m+1).

**Lemma 1 [P].** If sum_i b_i = 1, c = A1 and b^T A = b^T (I - C) (D(1)), then delta_alpha(v) = 0 for every tree v.
*Proof.* Phi([v]) = A Phi(v), and Phi(v∘•) = C Phi(v) because the extra leaf at the root contributes the factor
(A Phi(•))_i = (A1)_i = c_i at stage i. Also alpha(•) = sum b_i = 1. So delta_alpha(v) = b^T A Phi(v) + b^T C Phi(v) - 1·b^T Phi(v)
= b^T (A + C - I) Phi(v) = 0. QED [Also X: random rational D(1) tableaux, s = 5, 6, 7, all |v| <= 7.]

**Lemma 2 (product formula) [Q, P].** delta_{chi·psi}(v) = delta_chi(v) + sum_c chi(P_c) delta_psi(R_c), the sum over
the nonempty parent-closed vertex sets R_c of v (trunks), P_c the forest hanging off R_c (empty product 1).
Quoted from `../NOTES.md`, Section 2, Lemma 1 (proof given there; checked twice, `../../checks/effective_order_a`,
`_b`); it is the k = 1 case of Butcher (1972), Math. Comp. 26, Theorem 7.17 [Q via `../subgroup_BD/NOTES.md`,
Section 0, item 3]. [corrected, check A: more precisely, the m = 1 case of the identity in the proof of Theorem 7.17, p. 103 (L^2 = H); read by check A from the page image.] Since |R_c| <= |v|: if chi, psi are in H_m then chi·psi is in H_m (also for characters truncated
at order m+1), and e is in H_m for all m (`../NOTES.md`; also [X] here through the identity tests below).

**Lemma 3 [P; X for the orders used].** Let alpha(•) = 1, d(•) = 0, alpha in H_(p-1), and delta_d(v) = 0 for
|v| <= p-2. Then for every tree v with |v| <= p-1:

    E([v]) + E(v∘•) = E(v).                                                                                     (3)

*Proof.* Extend d to order p so that d is in H_(p-1) (put d([v]) := -d(v∘•) for |v| = p-1; the trees [v] have root
degree 1 and v∘• root degree >= 2 when p >= 3, so this is consistent; for p = 2 nothing is needed [check A, nit: for p = 2 the extension still sets d([•]) = 0; harmless, since every use has p >= 6]). This does not
change E on trees of order <= p (Section 1, last item). By Lemma 2, d·alpha and e·d are in H_(p-1), so
delta_{d·alpha}(v) = delta_{e·d}(v) = 0 for |v| <= p-1. Since (d·alpha)(•) = d(•) + alpha(•) = 1 = (e·d)(•),
subtracting the two relations gives (3). QED
[X] (`test_bseries.py`, item 6): with symbolic characters alpha, d in H (alpha(•) = 1, d(•) = 0; free symbols on the
trees of root degree >= 2, the other values eliminated by the relations), (3) is a polynomial identity for all 17
trees with |v| <= 5 (all trees, enough for p = 6) and for all 128 caterpillars with |v| <= 8 (caterpillars, enough
for p <= 9). Negative controls: with d generic (not in H), (3) fails for 7 of the 8 trees |v| <= 4; with one H
relation of d broken at order 8, (3) fails for 5 caterpillars.

### 2.2 The square system

Fix s and p, and let F(n) = the trees of order 3..n with root degree >= 2 (caterpillars only, for linear problems).
Unknowns: a_ij (i > j), b_1..b_s, and d(t) for t in F(p-1); d is extended to all trees of order <= p-1 by
d(•) = 0, d([•]) = 0 and d([v]) = -d(v∘•) (|v| >= 2) (`bseries.h_extend`); so delta_d(v) = 0 for |v| <= p-2 by
construction [P: delta_d(•) = 2 d([•]) = 0; for |v| >= 2, delta_d(v) = d([v]) + d(v∘•) - 0].
Equations:

    D(1):     sum_{i>j} b_i a_ij - b_j (1 - c_j) = 0,  j = 1..s       (c_j = sum_k a_jk)
    order 1:  sum_i b_i - 1 = 0                                       (this is E(•) = 0)
    E(t) = 0  for t in F(p).

| system | unknowns (a + b + d) | equations (D(1) + 1 + E) | fixed a_ij |
|---|---|---|---|
| (6, 6), all trees | 15 + 6 + 8 = 29 | 6 + 1 + 19 = 26 | 3 |
| (7, 7), caterpillars | 21 + 7 + 15 = 43 | 7 + 1 + 31 = 39 | 4 |
| (8, 9), caterpillars | 36 + 9 + 31 = 76 | 9 + 1 + 63 = 73 | 3 |

(The numbers of free coordinates agree with the solution-set dimensions 3, 4, 3 reported in `../NOTES.md`, Section 2
and 4 [N].)

**Proposition 4 [P].** At any real zero of the system of 2.2 (with the fixed coordinates at any values), the method
(A, b) has effective order >= p (for linear problems, if caterpillars are used), with processor d.
*Proof.* By D(1) and sum b = 1, Lemma 1 gives alpha in H, alpha(•) = 1; d(•) = 0 and delta_d = 0 on |v| <= p-2 by
construction. So (3) holds for |v| <= p-1. Show E(t) = 0 by induction on n = |t| <= p. n = 1: E(•) = sum b - 1 = 0.
n = 2: (3) with v = • reads 2 E([•]) = E(•) = 0. n >= 3: if t has root degree >= 2, E(t) = 0 is an equation of
the system; otherwise t = [v] with |v| = n-1 >= 2, and (3) gives E(t) = E(v) - E(v∘•), where E(v) = 0 by induction
and v∘• (order n, root degree deg(v) + 1 >= 2) is in F(p). For caterpillars the same argument runs inside the
caterpillars (v is a caterpillar iff [v] is; v∘• is then a caterpillar). QED

### 2.3 The certificates [I]

`cert.py`: start from the stored numerical method; fit d by Gauss-Newton on the E equations (A, b fixed); choose the
fixed coordinates as the columns left over by a greedy pivoted Gram-Schmidt on the row-normalized Jacobian (all left
over columns are a_ij columns, asserted); set them to the stored values rounded to 4 decimal places (exact rationals);
Newton (1200 bits) on the remaining square system; Krawczyk's test (`ballc.krawczyk`: K = -Y F(x0) + (I - Y F'(X))
[-r, r]^n with Y the inverse of the midpoint Jacobian, F'(X) by forward differentiation in balls over the box X,
pass iff |K_i| < r for all i) on the box X = x0 + [-r, r]^n, r = 1e-60. Passing proves that F has exactly one
zero in X (standard Krawczyk theorem). Fixed values enter as balls of the exact rationals; 1/gamma(t) exactly.

| box | method near | fixed a_ij (exact) | n | distance of the zero from the stored method [corrected, check B: free a, b coordinates only; counting the fixed coordinates too, m66_8 is 1.8e-5 and l89_3 is 4.1e-5] | contraction norm(1 - Y F') | max|K| |
|---|---|---|---|---|---|---|
| m66_2 | `s6_p6_eff_p6test_2` | a42 = 1853/1250, a51 = -1513/625, a54 = 8219/10000 | 26 | 4.6e-5 | 9.7e-54 | 9.7e-114 |
| m66_8 | `s6_p6_eff_p6test_8` | a53 = 8261/2500, a61 = 26309/2500, a63 = -63227/2000 | 26 | 1.5e-5 | 2.6e-52 | 2.6e-112 |
| l77_11 | `s7_p7_eff_cat_p7s7C_11` | a52 = 1503/1000, a62 = -3/4, a63 = -19143/10000, a72 = -2081/1000 | 39 | 6.4e-5 | 9.8e-53 | 9.8e-113 |
| l89_3 | `s9_p8_eff_cat_p8s9D_3` | a72 = -133817/10000, a73 = 86483/10000, a75 = 196977/10000 | 73 | 2.6e-5 | 2.5e-49 | 2.5e-109 |

The boxes (400-digit midpoints, radius, fixed values) are in `data/*.json`; logs `logs/cert_*.log`. Each zero is real
(real balls) and has real coefficients; the tableau of m66_2 to 30 digits (the full 110-digit midpoints are in
`methods/s6_p6_eff_cert_2.txt`; every coordinate is within 1e-60 of the value there):

    a21 =  0.529228597320764392238891706991
    a31 = -0.385355382841961534580877760888   a32 = 1.086642847830042982287824002330
    a41 = -0.246344368602800190061114422807   a42 = 1853/1250 (exact)                a43 = -0.462648047224702363385561209537
    a51 = -1513/625 (exact)                   a52 = 2.559724916872459264491461620186  a53 = -0.269840135402025255603701990714
    a54 =  8219/10000 (exact)
    a61 =  0.276817846074884485015136207961   a62 = 0.586696667268157346362361588934  a63 = 0.370935626750504166215970818391
    a64 = -0.177401588070441346351462629421   a65 = -0.057048552023104651242005985867
    b   = (0.205781625725545636522987047831, 0.457870434347142682408270554491, 0.407284722687750628861989453382,
           -0.161715962955785411713881729108, -0.020553594869487271807178847237, 0.111332775064833735727813520640)
    c   = (0, 0.529229, 0.701287, 0.773408, 0.690985, 1)

**Theorem 5 [P + I].** There is an explicit 6-stage RK method with real coefficients of effective order >= 6: the
unique zero of the square system in box m66_2 (Krawczyk) is such a method (Proposition 4). With p <= S_eff(p) [Q, P]: **S_eff(6) = 6**. Likewise S_eff^lin(7) = 7 (box l77_11) and S_eff^lin(8) <= 9 (box l89_3).

### 2.4 Effective order exactly?

Not needed for the stage counts and not proved. Each tableau has classical order exactly 3 [I: on the box, some
order-4 condition ball excludes 0; for linear problems on caterpillars]. Whether the effective order is exactly 6
(resp. 7, 8) was not examined. [Added from check B, checked once: the effective orders are exactly 6, 6, 7 (linear problems) and 8 (linear problems) [I + X + P]; the processor is unique once d(•) = 0 because the linearized conjugation maps are injective (exact ranks), and a square minor of the augmented order-(p+1) system has a ball determinant excluding 0 (`../../checks/seff6_b/CHECK.md`).]

### 2.5 Lower bound for linear problems [P]

`../../connections/NOTES.md`, Proposition 2 [Q] restricts to y' = My (constant M): only tall trees (chains) survive,
characters become power series R(z) = 1 + sum_n chi(chain_n) z^n, and the product (1) on chains gives the product
of the series (trunks and hanging pieces of a chain are chains). Chains are caterpillars, so the argument applies
verbatim to effective order for linear problems: R_alpha = exp(z) mod z^(p+1) forces b A^(p-1) 1 = 1/p! != 0, and
A^(p-1) = 0 for an explicit method with fewer than p stages. So S_eff^lin(p) >= p.

## 3. Checks on the certified boxes (`verify.py`, logs `logs/verify_*.log`)

On the whole box X (so at the certified zero):
1. The D(1) and sum b = 1 balls contain 0 [I] (consistency; they are equations of the system).
2. **All** trees of order <= p (37 for p = 6; 64 resp. 128 caterpillars): every E(t) ball contains 0, with radius
   below 1.4e-58, including the 18 (resp. 33, 65) trees not in the square system [I]. This is a consistency check of
   Proposition 4, not a proof that those E(t) vanish (Proposition 4 proves that). d on order-p trees was set to
   random rationals here (they cancel).
3. A second formulation: alpha(t) - (d^(-1)·e·d)(t), with the group inverse d^(-1) computed in balls, contains 0 on
   all trees [I].
4. Node and weight data (Section 2.3); all b_i nonzero [I].
5. Negative control [N]: a_s2 + 1e-6 (other coefficients fixed), d refitted by least squares over all its values
   (not restricted to H): residual max |E| = 1.1e-7, 8.3e-8, 1.1e-7, 9.4e-8.
6. Independent program: `../check_indep.py` (written for `../NOTES.md`, independent of the code here: trees as
   strings, cuts as edge subsets, project convention alpha*beta = beta*e) on the method files `methods/*.txt`
   (110-digit midpoints, beta = d^(-1)): max |residual| 2.1e-111, 9.2e-110 (p = 6), 4.0e-110 (p = 7, cat),
   9.2e-111 (p = 8, cat) [N, 110 digits] (`logs/indep.log`).

## 4. Tests of the formulation and code (`test_bseries.py`, log `logs/test_bseries.log`) [X]

1. (1) equals the character of the concatenated tableau "method 1, then method 2" on all 85 trees of order <= 7,
   three random rational pairs (3 and 4 stages).
2. e_theta·e_phi = e_phi·e_theta = e_(theta+phi) through order 7.
3. Positive control: Butcher's 7-stage method of order 6 (c = 0, 1/3, 2/3, 1/3, 1/2, 1/2, 1; my recollection of the
   tableau, confirmed by the test itself): classical order exactly 6; with d = identity, E = 0 on all 37 trees of order
   <= 6 and not on order 7.
4. Positive control: Butcher's (1969) 5-stage method (tableau in `../LITERATURE.md`): the order-by-order exact solve
   finds a unique d with d(•) = 0 through order 5 (order-4 values -1/960, -1/480, 1/960, 1/480, the negatives of the
   project's beta values, as expected for beta = d^(-1) with d = 0 on orders 2, 3), and order 6 is inconsistent.
   Negative control: a_43 + 1/1000, a_41 - 1/1000 (same nodes): inconsistent at order 3.
5. Lemma 1 on random rational D(1) tableaux.
6. Lemma 3 identity (with negative controls), Section 2.1.
7. E(t) does not involve d on trees of order |t| (generic symbolic alpha and d, all trees of order <= 7).

## 5. Method files (`methods/`)

`s6_p6_eff_cert_2.txt`, `s6_p6_eff_cert_8.txt`, `s7_p7_eff_cat_cert_11.txt`, `s9_p8_eff_cat_cert_3.txt`: lines
`a i j value`, `b i value` (110-digit midpoints of the certified boxes) and `beta <tree> value` (beta = d^(-1), the
project's convention, trees as bracket strings, [] = one vertex); header with source and residual.

## 6. The 11-stage method of effective order 9 for linear problems: not certified

`logs/rank_l911.log`: in the formulation of 2.2 (55 + 11 + 63 = 129 unknowns; 11 + 1 + 127 = 139 equations) the
stored method satisfies all equations to 4.5e-103 after fitting d, and the Jacobian has rank 128 [N: 60-digit SVD,
smallest singular values 2.3e-61, 6.1e-11, 2.2e-9]. So the solution set is (at least) a curve, and 11 of the 139
equations are locally dependent on the others. The count inside H (`../NOTES.md`, Section 2: 54 parameters,
64 conditions) predicts no solution, so the method owes its existence to some further structure. It has no C(2) or
D(2) structure [N: defects of order 1e-2]; its stages 8 and 9 are close (c = 0.5407, 0.5337) with large opposite
weights (4.19, -4.05). A Krawczyk proof needs a square subsystem plus a proof that the other 11 equations follow; I
did not find the reason for the dependencies. The same phenomenon appears at (8, 9) for linear problems: 3 of the 4
methods checked (`s9_p8_eff_cat_p8s9D_1, 2, 4`) have Jacobian rank 72 of 73 (one dependent equation; the left null
vector is spread over many equations, largest entries on D(1) at stages 8, 9), and one (`_3`) is regular; that one is
certified above (`logs/rank_l89.log`). [H] At those three methods the solution set has a component of dimension 4
where the count gives 3 (`../NOTES.md` reports local dimension 3-4).

Next step [H]: find the structure that makes equations dependent at these points (e.g. compute the left null space
symbolically along the solution curve, or look for the confluent limit of stages 8 and 9), prove it as a lemma
like Lemma 3, then certify the square subsystem.

## 7. What a checker should check

1. Definition (2) and the product (1) against Butcher and Sanz-Serna (1996), eqs. (8), (9)-(15), and the
   concatenation test.
2. Lemmas 1, 3 and Proposition 4 (the induction, in particular that v∘• has root degree >= 2 and lies in F(p), and
   that the caterpillar case stays inside caterpillars). Lemma 2 is quoted (checked twice before).
3. That `cert.py` imposes exactly the equations of 2.2 and that `h_extend` builds d as stated; that the Krawczyk
   routine of `ballc.py` is used correctly (exact midpoint x0, fixed values as exact rational balls).
4. Rerun `run.sh` (25 s, laptop) and compare the logs.

## 8. Reproduce

`sh run.sh` in this folder (laptop; needs FLINT through pkg-config, sympy, mpmath; compiles
`../../checks/orders20_23_exact/ballc.c` into `tmp/ballc.so`). Files: `bseries.py` (trees, product (1), RK
characters, H extension), `test_bseries.py`, `cert.py` (square system, Newton, Krawczyk; `--rank-only [--leftnull]`
for the Jacobian diagnostics of Section 6), `verify.py` (Section 3; `--write` writes the method file), `data/`
(boxes), `methods/`, `logs/`. No workstation job was run.
