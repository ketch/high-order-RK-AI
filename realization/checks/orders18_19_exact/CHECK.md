# Check of two existence proofs: order 18 with 39 stages, order 19 with 43 stages

Date: 2026-12-08. One independent checker (an AI agent); nobody else has checked this file. Not peer reviewed, not formalized.
Checked: `cgpt/certify-18-19/README.md` (written by ChatGPT, below "the text") with `common.py`, `halves.py`, `visible18.py`, `visible19.py`, `certify.py` and the modules they import.
Labels: [P] proved by hand (here or rederived here); [X] exact (sympy); [M] exact modulo random primes near 2^61, random parameters; [I] interval or ball arithmetic; [N] numerical; [Q] quoted, not rechecked.

## 1. Verdicts

**(A) Correct.** There is an explicit Runge-Kutta method with 39 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 18. Its order is exactly 18.

**(B) Correct.** The same with 43 stages and order 19; the order is exactly 19.

No wrong statement was found. **Some steps are not written down in the text, or only in notes that nobody had checked (Section 6). I supply them; no number changes.** The existence also follows from a second, shorter proof (Sections 3 to 5), whose computations use none of the authors' programs.

| | (A) | (B) |
|---|---|---|
| my enclosure against the stored decimals, all entries of A and b [I] | 1.26e-107 | 6.96e-98 |
| my enclosures against the authors' intervals [I] | 780 of 780 overlap, difference <= 8.6e-203 | 946 of 946 overlap, <= 1.0e-116 |
| (p+1) b c^p - 1 [I] | -3.7857094e-8 | -1.7536757e-5 |

(First line: difference divided by max(1, abs value).)

## 2. Notation

As in `../order15_28/CHECK.md` (C15), Section 2: words in A and C; J = integral from 0; P_j = polynomials of degree <= j; B(g,f) = int_0^1 g(1-t)f(t)dt; F_j = columns of combinations of words of length <= j whose polynomial is 0; rows of order j with their functionals on P_j; phi(w) = column of the word w, w^ = its polynomial; U_j = polynomials in P_j killed by the functionals of all rows of order >= j found so far (B_j in C15). K^S: columns that are 0 outside the set S of stages. e_i: unit row or column.
- **Lemma A** (one more stage; C15 [P]): a stage of order j with node x and functional nu is possible if nu is 0 on J U_(j-1) and on (t-x)U_(j-1), if the row sigma with the functional nu((t-x).) is 0 at earlier stages with the node x, and if the normalization zeta is not 0.
- **Lemma B** (join; C15 [P], stated there for 14+14 stages; the proof holds for any numbers of stages and any length N): if no left node equals a right node, the right words of length <= N-1 span all columns, and B(g,f) = 0 for g in U_l (right), f in U_j (left), l+j <= N, then the two halves can be joined so that all words of length <= N are integrated exactly and A1 = c. The weights on the right must then be nonzero to return to the usual form.
- Left half, in units of the scale d: u = t(t-1)(t-1/2)(t-k), h = Ju, v = t + e sum_(j>=2) h_j t^j/(j-1), om = Jv, j = J om, G = J^2 om, K = J^3 om; nu_i = functional of stage i; x_i = live left nodes.
- Right half: primes, variable z = (1-t)/c, polynomials v, om with the parameter D (`right_pol` in `stages.py`). y_1, ..., y_4: middle nodes from right to left (stages 18'..21'). X: node of 17'.
- Z = {2,...,14} in (A), {2,...,16} in (B); X4 = {2,3,4,6} (called X in the text).

## 3. The two halves [P], [M]

Every linear system for predecessor rows is overdetermined, and the programs test only that the residual interval contains 0. That proves nothing; what is needed is the hypothesis of Lemma A. It holds for these reasons. "Left over" is U_(j-1) after the stage.

*Identities [X]:* tv' - v = eh, so e Jh = tv - 2 om and e J(th) = t^2 v - 3J(tv); J(tf) = tJf - J^2 f; nu_7(h) = 0; nu_7(v) = 0 for the stated e(k).

**Opening (both methods).** Stages 1 to 7: C15, Section 3.

| stage, order | functional is 0 on | left over |
|---|---|---|
| 8, 5 | h, and (t-x8)u because u(1) = 0. sigma is a multiple of e_5 | U_4 = 0; U_5 = <h, v, w>, w = (t-x8)u; v belongs to it by the equation for x8 |
| 9, 6 | h, th, v, tv, om, (t-c_9)w. Jh, Jv, Jw are combinations of these | U_5 = <h,v> |
| 10, 6 | v, tv, om, g = (t-c_10)h | U_5 = <v>, U_6 = <v, tv, om, g> |
| 11, 7 | v, tv, t^2 v, om, t om, j, and (t-c_11)g | U_6 = <v, tv, om> |

**(A), type T'.** 12, 13: values 1, x, x^2 on v, tv, t^2 v and 0 on om, t om, j. Left over U_6 = <om>. 14: 0 on j and (t-c_14)om. Then U_6 = 0 and U_7 = <j, (t-c_14)om, f>, where f = (t-c_12)(t-c_13)v + r_0 om + r_1 t om + r_2 j is the polynomial of the five linear equations. 15 to 18 are evaluations (order 8) and need only (Jq)(x_i) = 0 on U_7. x1: j(x1) = G(x1) = 0 = (Jf)(x1); left over <j,f>. x2: G(x2) = (Jf)(x2) = 0; left over <f>. x3: (Jf)(x3) = 0; left over 0. x4 is free.

**(B), type S''.** 12, 13 as before with free nodes; U_7 = <om, t om, j, y>, y = (t-c_12)(t-c_13)v. 14 (order 8): 0 on om, t om, t^2 om, j, tj, G, g2 and (t-c_14)y. 15, 16: values 1, x, x^2 on om, t om, t^2 om. 17: evaluation at x1, G(x1) = 0. Then U_8 = <G, (t-x1)j, g1, g2>, all 0 at x1. 18 to 21 (order 9), f(x_i) - s_i f(x1): s_2, ..., s_5 are defined by the conditions on JU_8, and U_8 shrinks to <G,g1,g2>, <g1,g2>, <g2(x4)g1 - g1(x4)g2>, 0. For 18 the element (t-x1)j needs G(x2) = 0.
*Stage 22* (order 10): nu_22 = f(y5) + sum rho_i f(x_i) is 0 on JL and (t-y5)L, where L = U_9 = p P_3 + <T>, p = t prod(t-x_i), T(0) = 0, T(x_i) = s_i. These are six equations for y5, rho. Elimination of rho gives the quartic of the text ([M]: degree 4). L_a = kernel of nu_22 in L, dimension 4.

**Right half.** 1' to 13': C15, Section 4, and 12', 13' as the left stages 12, 13. Let R4 = <J^2 om, (z-X)J om, r3, r4>, with r3 = (z^2+bz+a)om + k3 J om and r4 = zv + b4 v + (c0+c1 z)om + c2 J om. The eight polynomials om, z om, z^2 om, Jom, zJom, J^2 om, v, zv are a basis of zP_7: determinant -(D+1)^5/105840000 [X]. So dim R4 = 4, and functionals that are 0 at 1 and on R4 are given by their values on om, z om, Jom, v. 14': (0,0,0,1). 15', 16': (1,x,0,0), x = the roots of z^2+bz+a. 17': (0,0,1,0). Each is 0 on what Lemma A requires. After them the functionals of order >= 8 are exactly those on P_8 that are 0 on R4 (both spaces have dimension 5).
18' to 21' (order 9) have the functionals B(.,l_i). Since B(Jg,f) = B(g,Jf) and (1-t) is multiplication by the variable of g, **the condition of Lemma A is: J l_i and (t-y_i)l_i are in <l_1,...,l_(i-1)> + (polynomials f with B(R4,f) = 0).**

*Test [M] (`modp.py`):* both left halves and the right half 1' to 17' (random X, r3, r4) with random parameters and roots in the prime field, three cases each. All overdetermined systems are solvable exactly, sigma is 0 at equal nodes, all rows annihilate the defects of their order. dim F_2, ... = 1, 2, 3, 5, 7, 9, 13 for T' and 1, 2, 3, 5, 7, 9, 12, 16 for S''. If one s_i is changed the systems are inconsistent.

*Equal nodes [I]:* only 6 = 7 on both left halves and 12 = 15 in (A), besides 4 = 5 and 4' = 5'. At stage 7 sigma is a multiple of e_5, at stage 15 sigma = 0. So both places with the argument `omit` are exact.

## 4. The middle part

| statement of the text | how it is established | result |
|---|---|---|
| (A): the six equations give all conditions on the flag p_1..p_4 | [P]: with alpha = phi J^2, gamma = phi J^3 and J^2(tf) = tJ^2 f - 2J^3 f one gets alpha = R = 0 on p_0 and Jp_1 from the first three equations and the formula for X'; on Jp_i - sum a_ij p_j from equation 4 and the formulas for a_ij. Equation 5 and the value of a_43 give r3, equation 6 (rank 4 of a 5 x 5 matrix) gives r4 | right |
| (B): E(l_1) = E(tl_1) = 0; on the kernel of alpha and R the five numbers E(f) are combinations of B(om,f), B(z om,f), B(z^2 om,f), B(J om,f), B(v,f), B(zv,f) | [P]: there phi(J(tf)) = X' phi(Jf), so f^ = f + phi(Jf)(const + const t)l_1 | right |
| (B): four equations | [P]: alpha(Jl_3) = 1, alpha(tl_3) = H, alpha(tl_4) = 1, alpha(Jl_4) = 0 give the coefficients of l_2 (1, H, 1, 0). What remains are the dependencies modulo S in items 1 to 4; one coordinate of E(Jh), E(l_3) is certified nonzero | right |
| dim M = 5 | [P]+[I]: five tests of rank 5 on the ten-dimensional tP_9; the five polynomials `Mpol` satisfy them exactly by the two lines above (the program tests only "contains 0") and are independent | right |
| M + L = tP_9 | [I]: regular 10 x 10 matrix in `join` | right |
| M + L_a = ker nu_22 | [P]: both parts are in the kernel (nu_22 is 0 on JL, (t-y5)L and L_a), the sum is direct, 5 + 4 = 9 | right |
| the dependencies in the quotient give predecessor rows | [P]: Section 3, last condition for 18' to 21'; for 22' because M + L_a contains Jp and (t-y5)p | right |

**Krawczyk tests of the authors** [I]. Outward rounding in `iv.py` (read; products, quotients, square roots), interval derivatives on the whole box, strict inclusion. The minors and coordinates are recorded in the first evaluation and kept for the others, so the three evaluations belong to one function. All hidden divisions are checked on the box. The opening roots enter as intervals in F(x0) and F'(box), and the preconditioner is one fixed matrix. So for *every* opening value in the enclosure, in particular the exact one, there is a regular zero. After the test the program selects minors again. This is harmless: at the exact zero the equations hold, and each certified regular minor gives the same solution.
**Algebraic:** regular zeros of rational systems over the previous field, real square roots of certified positive numbers, and rational operations.

**My systems** (`visible.py`): the conditions themselves, nothing eliminated.

| | unknowns = equations | box, norm of 1-YF' |
|---|---|---|
| (A) opening | 5: e, k, x8, x1, x2 | 1e-150, 5.3e-144 |
| (A) join: B(R4, .) = 0 on p_0, Jp_1, Jp_i - sum a_ij p_j | 20: d, x3, x4, y_2..y_4, six a_ij, eight coefficients of R4 (c, D, y_1 fixed) | 1e-120, 3.8e-105 |
| (B) opening | 4: e, x8, x1, x2 (k fixed) | 1e-150, 1.8e-148 |
| (B) stage 22 | 6: y5, rho_1..rho_5 | 1e-110, 2.3e-106 |
| (B) join: B(R4, .) = 0 on Jl_i - ..., (t-y_i)l_i - ..., i = 1..4 | 32: d, c, D, R4 (8), flag in L_a (6), coefficients (12), y_2..y_4 | 1e-90, 2.1e-71 |

All tests passed, and passed again with boxes smaller by 1e-170.

## 5. Word conditions and all trees

**Second proof of the word conditions [P]+[I].** Use Lemma B.
- (A): 18 left stages and 1' to 21', N = 17. The nine functionals of order >= 8 on the right are independent on P_8, those of order >= 7 on the left have rank 8 on P_7 [I]. So U_l = 0 for l <= 8 on the right and U_j = 0 for j <= 7 on the left, and l = 9, j = 8 is the only case. There f is 0 at 0, x1, ..., x4, so f is in <p_1,...,p_4>, and g is killed by B(.,p_i).
- (B): **22 left stages (with stage 22) and 1' to 21'**, N = 18. U_l = 0 for l <= 8 on both sides [I], and l = j = 9 is the only case: f is in L_a, and g is killed by B(.,l_i), i = 1..4.
- No left node equals a right node, also for dead stages (smallest distance 0.0038 and 0.107); the right words of length <= 8 span K^21; all right weights are nonzero (smallest 4.6e-13 and 3.6e-23) [I].
- The joined method is unique, because left words of length <= N-9 span all left columns [I]. `build.py` computes it from linear equations on such words.

**The proof in the text** (graph coordinates) is different and also right. I checked each step:

| statement | result |
|---|---|
| q(Jf) = A_2 q(f), q(tf) = Yq(f) on L (on <p_i> in (A)) | right [P]: by construction rA and rC of a row r = (-tau, zeta) of order 9 are combinations of the earlier rows of order >= 8; the first nine are independent on P_8, so the combination is the stated one |
| q(f)_i = eta_i f(y_i) + rho_i f(x) | right: q(gp)_i = g(y_i)q(p)_i, degrees <= 9 (A), <= 10 (B); p(y_i) is not 0 [I] |
| q(Jf) - A_2 q(f) = lambda f(x); lambda s = 0, (rho C_L - Y rho)s = 0 | right: T is in L and has the live values s. So the tests "contains 0" in `join` are exact equations |
| suffixes of length <= 9 (10): right coordinate q(f) | right: the live part of a left defect is 0 up to degree 8 in (A), a multiple of s up to degree 9 in (B) |
| prefixes of length <= 8, correction at stage 1 | right: for f = t^i, i >= 1, both terms are pairings of length <= 8; i <= 4 (5) is enough to determine the values at the nonzero live nodes; stage 1 is 0 in every nonempty suffix. 8 + 9 = 17, 8 + 10 = 18 |

**Supports [P]+[I].** Rows of order >= 4 on the left: e_1, e_5, nu_6, e_7 - a e_5, e_8 - const e_5; all later rows are built from rows of order >= 5, so they are 0 on X4. Hence F_3, F_4 are in K^X4. F_2 = <e_2>: Ac - c^2/2 is 0 at 3, 4, 5, and at 6 because the row of stage 6 uses rows that are 0 at stage 2.
The number of independent rows of order >= 5, >= 8 (A), >= 9 (B) gives dim F_5 <= 5, dim F_8 <= 13, dim F_9 <= 16 on the left. The certified ranks are *at least* these numbers, so the spaces are the full kernels: F_5 contains K^X4, F_8 = K^Z in (A), F_9 = K^Z + <t> in (B), where t is the live profile (1,s_2,...,s_5 and its value at 22). In (B) F_8 is in K^Z, because e_17 has order 8.
*Continuation to the right:* let u_i be a combination of words of length <= 8 with b u_i = (rho_i, e_i) in the coordinates with right weights 1. Then rho_i(C-y_i) annihilates F_8 (F_9 of the 22 stages in (B)): the length is 8+1+8 = 17, 8+1+9 = 18. So rho_i = 0 on Z, the elements of K^Z continue by 0, and b = 0 on Z.

**All trees [P].** Claim: the product of the stage vectors of a forest with n <= p-1 vertices is kappa c^n + d with d in F_n. (In (B), for n = 18, d is in F_18 + <t^2>.) A forest is one tree (A maps F_(n-1) into F_n) or a product of two smaller forests. This covers products with any number of factors, because the induction is over forests. Products of defects d_i d_j, i >= j, i+j = n:

| j | (A), n <= 17 | (B), n <= 18 |
|---|---|---|
| 1 | d_1 = 0 | same |
| 2 | multiple of e_2 | same |
| 3, 4 | in K^X4, in F_5, and n >= 6 | same |
| 5 to 8 | in K^Z = F_8, and n >= 10 | in K^Z, in F_9, and n >= 10 |
| 9 | does not occur | only (9,9): K^Z + <t^2> |

b annihilates F_(p-1). In (B) one equation remains: **b t^2 = 0.** The middle and right stages need no separate treatment, since all spaces are spaces of columns of the whole method.

**The equation b t^2 = 0.** Mixing of 4' and 5' (equal nodes): A -> SAS^-1 with SC = CS, S1 = 1. Functionals, kernels, the left half and all supports are unchanged, so the word conditions and everything above hold for every theta other than 1. The weights and the numbers b_i t_i of the two stages are multiplied by S^-1; this gives the formula of the text. The terms in U^2 cancel, and the solution is right [P]. All its denominators and 1+U exclude 0 [I].
Mine: b t^2 = sum over left b t^2 + sum over right (rho_i t)^2/b_i, computed from the join for each theta. It is 1.0027e-247 at theta1 - 1e-250 and -1.0027e-247 at theta1 + 1e-250, and no denominator vanishes between [I]. So there is a zero; theta1 differs from the stored theta by 1.7e-100. It is algebraic as a zero of a nonconstant rational function with algebraic coefficients.

## 6. What had to be added

None of these points changes the result. The arguments are mine.
1. **Solvability of the predecessor systems** (`Half.lift`, 29 stages in (A), 33 in (B)). The text refers to notes that were marked "short, not checked by anyone else". Section 3 gives the reasons, confirmed by [M]. The gap of earlier proofs (elimination that skips pivots) does not occur: `fit` uses all available functionals and certifies that they are independent.
2. **Why the rows of 1', 14' to 17' represent the five polynomials V (or M).** The text uses it and does not say why. Reason: V and the functional f(0) are both 0 on R4, dim R4 = 4 because D is not -1, and five independent functionals of P_8 (dimension 9) that are 0 on R4 span all of them. The same argument justifies `fit(duals, ...)` in `join`, which has no residual test.
3. **`refit` solves four of five equations.** The fifth follows from r3; the right sides (0,0,0) and (1,x,x^2) satisfy this relation.
4. **The branch with 1e-53 has no effect.** The second functional is a multiple of f(0) (values on z..z^8 below 1e-168, value at 1 not 0 [I]). Adding a multiple of f(0) to a functional adds a multiple of e_1 to its row and leaves the stage unchanged [P]. The difference that is compared is exactly 0, so the program always takes the value 0. Each other value would give the same method.
5. F_2 = <e_2> is stated without a reason (Section 5).

*All places that test "contains 0":* `lift` (1.), `omit` (Section 3), `Mpol` (Section 4), three in `join` (Section 5), `gram` (follows from the formula). *Fixed numbers:* c_10 = 17/20, c_14 = -3/10, c_2 = d/3 and the header values are arbitrary rational numbers for which the tests pass.
*Nonzero numbers [I]:* every zeta, eta_i, 1-theta and distance of nodes that is used is a divisor and is checked by the interval division.

## 7. Own programs and tests

FLINT balls, 4000 bits, through `../orders20_23_exact/ballc.c` and `ballc.py` (tools of an earlier check). No code is shared with the authors. Shared: starting values, the fixed rational numbers, the choice of representatives of the functionals, and the formulas for the classical stages 1 to 5.

| file | content | time |
|---|---|---|
| `ident.py` | identities and determinant of Section 3 [X] | 1 s |
| `stages.py` | Lemma A over balls and prime fields, both halves | |
| `modp.py` | halves modulo primes [M] | 3 s |
| `visible.py` | nonlinear systems [I] | 1 s |
| `build.py` 18, 19 | halves, ranks, join, theta, comparison [I] | 2 s, 8 s |
| `trees.py` 18, 19 | all rooted trees by spans [N]: orders 1 to 18 <= 9.2e-501, orders 1 to 19 <= 9.4e-154; order p+1 fails | 2 s, 9 s |
| `controls.py` | 57 controls | 3 s |
| `audit.py`, `audit_controls.py` | the authors' programs in a copy with logging; controls | 40 s in all |

`sh run.sh COPY WORK` runs everything (67 s, one core). Logs: `logs/`. `tmp/` is scratch.

**Negative controls.** 1e-40 added to a center or to one equation: Krawczyk's test fails in all 26 cases. One number of the halves (k, e, x8, x_i, s_i, y5, rho, X, R4, y_i, c, D) changed by 1e-40: a residual excludes 0 in all 31 cases, and in all 18 cases with the authors' programs. theta changed by 1e-20: all trees hold through order 18 and order 19 fails, as Section 5 predicts.
**Rerun of the authors' programs:** output identical to `verify18.log` and `verify19.log`. My balls lie inside their intervals for 766 of 780 and 845 of 946 coefficients. In the other cases their interval is narrower than my ball (for example exact zeros of b); all overlap.

## 8. Versions, and what was not checked

SHA-1 (first 12 digits) of all files: `logs/sha_start.log`, the same at the end. README 7ad2987d057b, certify f3f3d742feee, common d95b8c2b7c32, halves ae2c2239c94a, visible18 1ddffe278fd9, visible19 ed975d69d80b.
*Needed by the proof:* the folder `cgpt/certify-18-19/` (not in the repository during the check, added with it). All other files that the programs open are tracked and unmodified.
*Quoted [Q]:* Lemmas A and B and the stages 1 to 7 and 1' to 11' from C15 (read, used; 1' to 11' and 1 to 7 confirmed by [M]); FLINT; sympy. *Not checked:* lower bounds, minimality, the searches, the order-20 part of the notes.
