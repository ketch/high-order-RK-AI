# Check of `../../growth10/NOTES.md`: d_(k+2) >= d_k+5 for k >= 9

Date: 2026-12-08. Check by one AI agent that did not write the notes. Not peer reviewed, not formalized.

## Verdicts

- **k >= 10: the theorem is correct.** The proof by hand has one false sentence (Lemma 4 (ii)); the bound x <= 4 stated there is true, and the gap is closed in Section 2.1.
- **k = 9: the theorem is correct, but the proof in the notes is incomplete.** "deg U <= 8" in Section 6 does not follow, and the computation in the notes does not cover deg U = 9. The gap is closed in two ways that do not depend on each other:
  - by hand (Section 2.2): Lemma 6 also holds for the down stage. Then seven rows before a down stage are impossible, k <= 8 follows in Section 5, and **Section 6 and its computation are not needed at all**;
  - by computation (Section 2.3): the missing planes with deg U = 9 have no solution either, exactly over Q.
- **The table of lower bounds is correct** (47, 51, 53, 56, 59, 63, 65, 68, 71, 75 at orders 22 to 31, and all orders up to 100).
- **A hypothesis is missing in the statement:** the tableau must have the fewest stages for its order (as in [S2] and [G9]). This is enough for the stage bounds.

**The repairs 2.1 and 2.2 are mine and were checked by nobody else.** For k >= 9 the theorem now depends on 2.1 and on 2.2 or 2.3.

Labels: [P] proved by hand here; [X] exact over Q or integers; [M] modulo a prime; [N] numerical; [Q] quoted from an earlier checked file, not proved again.
Notation as in the notes. In particular d_k = dim F_k; R_k(s): rows on the stages <= s orthogonal to F_k; V_k: polynomials of degree <= k that vanish at 0; U_k(s): the elements of V_k killed by R_k(s); x = dim U_k(s), b = dim U_(k+1)(s) - x; X(s): rows of R_k(s) that act as 0 on V_k; s_X: the first stage with X(s_X) != 0; J: integral from 0; Q_1(W) = W+tW+JW.

## 1. Statement by statement

| statement | verdict | what was checked |
|---|---|---|
| Table of effects of a stage | correct [P] | Derived again. "Without effect" needs X(s-1) != 0, by (Q1) |
| U_j(n) = 0 for 2j <= p | correct [P] | Also for the rows at 2j = p: only polynomials that vanish at 0 occur, and the pairing of tP_(j-1) with P_(j-1) is nondegenerate |
| (Q1) to (Q6) | quoted correctly | Compared with [S2], where they are proved for the method and both forms of the transposed tableau. (Q1) "the first stage of R_(k+1) is a beta" does not need X = 0. (Q2) does not depend on the number of alpha. (Q5): the eigenvalues are the nodes of the new stages, by the filtration by stages [P] |
| Lemma 1 (i), (ii), (iii) | correct [P] | tJp = const J(Jp) by orders and degrees; needs x >= 2 |
| Lemma 2 | correct [P], [M] | Section 1.1 |
| Lemma 3 | correct [P], [M] | Section 1.1. "All later nodes are 0" for a monomial space needs an argument and holds only for states with x >= 2 (2.1) |
| Lemma 4 (i) | correct [P] | Uses only Lemma 1 and (Q5), so there is no circle with Lemma 3 |
| Lemma 4 (ii), down stage | correct [P], [M] | |
| Lemma 4 (ii), no down stage | **result correct, one sentence false; repaired** (2.1) [P], [M] | |
| Lemma 5 | correct [P], [M] | Section 1.2 |
| Lemma 6 | correct [P], [M] | Section 1.3 |
| Section 5, list of cases | complete [X] | `cases.py`: enumeration of all sequences of events from the statements of the lemmas. Largest k: 9 as in the notes, 8 with 2.2 |
| Range 2(k+1) <= p, lem:two for k and k+1 | correct [P] | k+1 <= p/2 <= p-5 since p >= 20 |
| Section 6, "deg U <= 8" | **not proved; gap closed** (2.2 or 2.3) | |
| Section 6, form of U, finitely many planes | correct | Lemma 3 (a) of [G9] [Q]; gg' = n(n-a) from the leading coefficients, and a = n would give a monomial [P]. The nonvanishing of (z1,z2) at xi != 0 [P] |
| Section 6, the second form and v = 0 | correct [P] | |
| (6.1) and its extension to V_10, V_12 | correct [P] | F(t^12) is fixed by f2 at t^11. The value of f1 at t^11 then agrees, because (4.3) for f1 at t^10 is 12 f1(t^11) = x F(t^11)+ka f2(t^11) |
| `seven_rows.py`, result "none" for deg U <= 8 | confirmed [X] | Own program `planes10.py` (2.3) |
| Section 8, table | confirmed [X] | Own program `bounds10.py` (Section 3) |

### 1.1 Lemmas 2 and 3 [P]

*Lemma 2.* g(J .) and g((t-c') .) vanish on W' = W cap ker f, so they are multiples of f on W. y(0) = 0 because c' != 0. The cases "all y in W", "some y in W1 but not in W", "some y not in W1" are exhaustive.
Induction: W~ has dimension x+1, is regular, and lies in the same V_D, because y = z1' with z1 in W. So x <= D, and Case 3 cannot occur for x = D. The lemma is applied to W~ with the node c' != 0 and gives Sigma(W) in {0,c'}. All hypotheses are met.
*(2.2).* Recomputed. The only divisions are by F_(i+1) != 0 (i+1 >= j), c and i+1. A zero of i-ka is allowed, because the equation is used in the form F_(i-1) = F_i(i-ka)/(ic). In the case j >= d+3 the factor i+1-ka = i+1-j is not 0 for i >= j. The cases j = d+x and j = d+x+1 are as stated.
"f is not a multiple of f_0" covers also W = t^(d+1)P_(x-1), which is not regular.
*Lemma 3.* The argument compares two consecutive uses of nonzero nodes, so it applies to the second and third use in the same way. At the state where X is used x >= 3 (otherwise the next state has x = 1), as Lemma 2 needs. In the case Sigma(W) = {0} all divisions are by c', X or X-c'.

### 1.2 Lemma 5 [P]

(3.1) is row i of A^2y-CAy+ACy = 0. While W is not killed, there is no alpha and no down stage, so b = 2 stays. Hence the functionals found so far have the same rank on W1 and on W, which is "S is independent on W".
S is spanned by some of f_0, f_X, psi: in the case g = be f_X, be != 0, f_X is in S. dim Phi_X(W) = 1, since two independent elements would span all functionals that kill JW, including f_0. In the last case G has dimension x-1 >= 2, so it contains a monomial. After W is killed S = L is still independent on W, so the computation stays valid.

### 1.3 Lemma 6 [P]

That A and C act on Q needs R_(k+2)(M)A, R_(k+2)(M)C in G, which holds, and the relation CA = AC+A^2 on Q follows because R_(k+1)(s) cap R_k(M) = G. The bound of e0: if M is a beta, (Q2) at M-1; if M is an alpha, (Q3) at M-1 (then the rows are alpha, beta, beta). dim K1 <= 2 since A is injective.
If q >= 3, A^2 = 0 gives dim ker A = 2 on Q, so K1 cap G = 0 and K1A = G. (4.1), (4.2), the entries at e and e', u = -1 and (4.3) were recomputed. All agree.

## 2. Gaps and repairs (mine)

### 2.1 Lemma 4 (ii), monomial spaces [P]

The notes say: "If some W != 0 is spanned by monomials, all later nodes are 0, also the last one." **This is false.** Let W = <t^a,t^b>, b > a+1, W1 = <t^a,t^(a+1),t^b,t^(b+1)>. The functional that kills tW and v = t^a-m t^b, m != 0, is allowed with node 0. The next state is <v>, and for every c != 0 it can be killed by a stage with node c: put g(t^(b+1)) = 1, g(t^(a+1)) = m(a+1)/(b+1), and choose g(v) so that g((t-c)v) = 0. `tails10.cpp` finds such states (column L4x).

*What is true.* Let W be spanned by monomials, b = 2. If W is not regular, W = t^dP_m, every functional kills t^(d+1)P_m, the next space is t^(d+1)P_(m-1), and all later nodes are 0.
If W is regular, W = t^aP_m+t^bP_l with b > a+m+1. A first functional (node 0) is a combination of the coefficients of t^a and t^b. If only one of them occurs, the next space is again spanned by monomials. Otherwise the next space is W' = t^(a+1)P_(m-1)+t^(b+1)P_(l-1)+<v>, v = t^a-r t^b, r != 0.
If m+l >= 1, the node c at W' is 0. Suppose c != 0, with functional g. For a monomial w in W' the conditions g(Jw) = 0 and g((t-c)w) = 0 give g(w) = 0. So g(t^(a+1)) = 0 or g(t^(b+1)) = 0 (one of them is in W'), and g(Jv) = 0 gives the other one. So g(tv) = 0 and g(v) = 0, and g = 0 on W'. Contradiction.
The node 0 has now been used twice, t maps W into the present U_(k+1) by (Q5), and by dimension this is tW. So the present U_k is W cap tW, again spanned by monomials. **So all later nodes at states with x >= 2 are 0.** This is what Lemma 3 needs.

*The bound x <= 4.* The last node c can be different from 0 only if the last monomial space that is not 0 is <t^a,t^b> as above and is followed by <v>. If c = 0 or c = X, all nodes are 0 or X, each with multiplicity <= 2, and x <= 4.
Let c != 0, X. The last space is E = <Jv,(t-c)v>. If X had multiplicity 2, all elements of E would vanish at X, so v(X) = 0 and (Jv)(X) = 0. This means X^a = r X^b and X^(a+1)/(a+1) = r X^(b+1)/(b+1), so a = b, a contradiction. So X has multiplicity <= 1, and x <= 1+2+1 = 4. QED

### 2.2 Seven rows cannot be followed by a down stage [P], [M]

*The gap.* Section 6 says that the down stage gives a row of R_10(s_X) that is 0 on V_9. The definition of a down stage gives only a row of R_9(s_X) that is 0 on V_9: a row r of R_10(s_X) acts on V_9 like some r0 in R_9(s_X-1), but r0 need not be in R_10. (Example, from `../step_two/CHECK.md`, test 1: alpha rows that act as E2, E1, then a beta that acts as E1.
It is a down stage, and no row of R_(k+1) acts as 0 on V_k.) So the coefficient of t^10 need not be in the span of the rows, and deg U = 9 is possible as far as this argument goes. The notes themselves say that deg U <= 8 is essential for their second check.

***Lemma 6' [P].*** *Let both alpha and both beta be before s, let s be a rho, and X(s-1) = 0. (X(s) may be different from 0.) Then dim R_k(s) <= 7.*

*Proof.* Suppose dim R_k(s) = 8. By Lemma 6 there are seven rows before s: e0 = 0, q = 3, or e0 = 1, q = 2. Notation of Section 4 of the notes for the stage s-1.
Three facts hold for s without X(s) = 0:
- *(Q6) holds for f in R_(k+2)(s).* N = fCA-fAC-fA^2 is in R_k and acts as 0 on V_k. If f ends at s with node c, then fCA = c fA+f(C-c)A, so N ends before s. So N is in X(s-1) = 0.
- *A is injective on R_(k+2)(s).* Let fA = 0 and f end at s, node c, s0 = f(C-c) in R_(k+1)(s-1). (Q6) gives s0A = 0, so s0 = 0, fC = cf and f = 0 by (F2) of [S2].
- *On Q' = R_(k+1)(s)/G, of dimension q+1, C is diagonalizable, A^2 = 0 and AC = CA,* as in Lemma 6. The kernel of A on Q' is the image of K1' = {f in R_(k+2)(s): fA in G}.

*e0 = 0, q = 3.* dim K1' <= dim G = 2, so K1' = K1 = <f1,f2>. dim Q' = 4, so the image of A on Q' is the kernel. So there is f4 in R_(k+2)(s) with f4C = x'f4+s4, f4A = f2+l4, s4 and l4 in G. (Q6) for f4, part in G:
 s_2+l'+(Y-x')l4 = 0. By (4.1) and u = -1, s_2 = l'+mu(l') = vl. (Y-x')l4 is a multiple of l, since Y(l) = xl and Y(l') = x'l'. The coefficient of l' is 1. Contradiction.

*e0 = 1, q = 2.* rho A = g, rho C = xi rho, gC = xi g-gA, xi != 0, rho acts as f(xi) after scaling. G = <g,rho,h>, h ending at M. dim Q' = 3 needs dim ker A >= 2 on Q'. The kernel is K1'/<rho>, so dim K1' = 3, K1'A = G, and there is f in R_(k+2)(s) with fA = rho. It ends at s (Lemma 6 excludes it before s). Let c be its node, s0 = f(C-c). (Q6): s0A = (xi-c)rho+rho A.
 If c = xi, then s0 = rho, but f(C-xi) is 0 at the last stage of rho, which has the node xi. Contradiction.
 If c != xi, h' = (s0-rho)/(xi-c) is in R_(k+1)(s-1) and h'A = rho. Write h' with G, f1, f2, where K1 = <rho,f1>, f2A = f1+(G). The f2-part is 0 (compare f1), the f1-part is 0 (f1A has an h-part, since rho is not in K1A; the other terms end before M). So h' is in G, and it ends at M, because a combination of gA and g is not rho. Take h = h'.
 Then h(Jy) = y(xi), so h acts on V_(k+1) as y'(xi)+m y'(0), and hC acts on V_k as y(xi)+xi y'(xi).
 After scaling f1A = h+ka rho, f1C = x f1+s1, s1 = s11 g+s12 rho+s13 h. (Q6) for f1 gives hC = xh+[(x-xi)ka-1+s13]rho+(s12-ka)g+s11 gA.
 The functionals y'(xi), y'(0), y(xi), (Jy)(xi), (J^2y)(xi) are independent on V_k for k >= 5 (on t^j, j >= 2, a relation is a polynomial of degree <= 3 in j with k-1 >= 4 zeros). So x = xi, m = 0, and hC = xi h+rho as rows. At the last stage of rho (node xi) this gives rho = 0. Contradiction. QED

*Consequence.* In the first line of the table in Section 5, s_X is a rho, because both alpha and both beta were used. So there are at most 6 rows before s_X, and k <= 6+2 = 8. The other lines give at most 8. **So Theorem 1 holds for all k >= 9 by hand, without Section 6.**

*Test [M]* (`eighth_row.cpp`): abstract model with diagonal C, (Q6), (F2), and injectivity of A only before the last stage; for every node the possible new rows are the solutions of a linear system.

| base | P | states with 7 rows (6 rows for e0 = 1) | of these with a possible further rho |
|---|---|---|---|
| e0 = 0 | 7, 11, 13 | 73068, 125284, 108584 | **0, 0, 0** |
| e0 = 1 | 7, 5, 11 | none with 7 rows; 24891, 49633, 21523 with 6 | 14069, 30176, 11350 (seven rows in all, as Lemma 6' allows) |

*Control:* for e0 = 0 about 90 percent of the states with 6 rows admit a further rho, so the program does find rows when they exist.

### 2.3 The computation for k = 9, with the missing degree [X]

`planes10.py` is a separate program: the planes come from linear algebra, the unknowns are F on V_12, x+x', xx', ka, and the determinant is formed from F, SF, TF, S^2F, STF, S^3F, S^2TF, so it depends on F alone. Groebner bases over Q (sympy, as in the notes; the system and the variables are different).
- n <= 9 (deg U <= 8), the cases of the notes: no solution for any plane. Agrees with `seven_rows.py`.
- **n = 10 (deg U = 9), the cases missing in the notes: no solution for any plane a = 2, ..., 9** (a = 9 is a monomial plane). With this the argument of Section 6 is complete. Q_3(U) has degree 12 here, so nothing is cut off.
- *Control:* without the determinant there are solutions for every plane that is not spanned by monomials, n = 6, 7, 8. (`seven_rows.py` finds none for a = 2, n = 7, 8. It considers only F that are not 0 on V_9; my program also admits F that live in degrees 10 to 12.)

The planes with deg Q_1(U) = 10 in `front7.log` do not contradict this: `front7.cpp` does not impose the form of U from Lemma 3 (a) of [G9].

## 3. Lower bounds [X]

`bounds10.py` imports nothing from the repository. N(g,h) is computed by its own longest-path program from the statements in [S2] (13, 18, 23, 28 for (2,2) to (2,5), 25 for (3,2), as in [S2]), the least dimensions by a shortest-path search.
- Without Theorem 1: equal to `figures/lower_bounds_100.txt` at all orders 17 to 100.
- With Theorem 1 for k >= 9, and for k >= 10 only: equal to `count10.py` at all orders 17 to 100.
- *Which pairs may be used.* p = 2q: columns up to degree q, rows up to q-1. p = 2q+1: both up to q. Every pair (k,k+2) has k+2 <= q, so 2(k+1) <= 2q-2 < p.
- Quoted [Q]: d_5 >= 5, d_9 >= 14 at both ends for p >= 18, dim 7 in degree 5 for rows without an end column, lem:two, the inequality of `superlinear/PROOF.md`.

| p | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 40 | 50 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | 46 | 49 | 51 | 54 | 56 | 59 | 61 | 64 | 66 | 69 | 96 | 129 | 166 | 240 | 328 |
| **k >= 9** | 47 | 51 | 53 | 56 | 59 | 63 | 65 | 68 | 71 | 75 | 101 | 135 | 172 | 246 | 334 |
| only k >= 10 | 46 | 49 | 52 | 56 | 58 | 61 | 64 | 68 | 70 | 73 | 100 | 133 | 170 | 244 | 332 |

## 4. Tests of Lemmas 2 to 5 [M]

`tails10.cpp` builds the states with b = 2 backwards from the last space, over F_P, with all nodes in F_P and with (Q5).

Modes: A, every last plane E; C, the same with a faster start; B, a down stage comes next. Runs: A for (P,D) = (7,5), (11,5), (7,6); B for (7,6), (11,7); C for (11,6), (11,7) and one quarter of (13,7); D is the largest degree.

- Lemma 3 (equal nonzero nodes at states with x >= 2): no violation. Lemma 4 (x <= 4): no violation; x = 4 occurs in modes B and C, so the bound is sharp for single states.
- Lemma 5: for every state found with x >= 3 that contains no monomial, the functionals allowed by (3.1) span a space of dimension <= 3 < x+2.
- *Controls.* Without (Q5) x = 5 occurs 213022 times in mode B, so the test of Lemma 4 can fail. For x = 2 the functionals allowed by (3.1) span everything for some planes (for example 630 of 5530), so the test of Lemma 5 can fail too.
- The false sentence of Lemma 4 (ii): a monomial space W with x >= 2 and a last node != 0 occurs in modes A and C (for example 400 states for (11,5)).

## 5. Stored methods [N]

`data10.py`, both ends of 69 stored files of orders 20 to 31 (all files `realization/moderate/explicit*/methods` and `cgpt/*/s*-p*.txt` of order >= 20), 138 ends, 130 digits. Degrees up to q+1, q = floor(p/2), since the theorem covers k+2 <= q+1.
A degree counts as decided only under the conditions in the header of the program: gap between accepted and rejected norms >= 1e10, accepted norms >= 1e-30, growth, and a gap >= 1e20 where the two scalings of the stages do not agree.

- **No violation in the 444 decided pairs (k,k+2), k >= 9, of 460.** The smallest value of d_(k+2)-d_k is 7, so the data are not close to the bound 5. The smallest gap at a decided degree is 1e20.
- 16 pairs at 13 ends are undecided (the last one or two degrees, coefficients too large for the stored digits). One end has no decided pair: the right end of `cgpt/exact-stage-gaps/s49-p20.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), a method with a coefficient of size 2e63.
- At 16 ends the two scalings do not both decide all degrees; there the result with the smaller dimension is used from that degree on (`logs/data10.log` gives both).
- Consistency: (q+1)+d_q+(dimension for the rows) <= number of stages holds for all 68 files where both are decided. The d_k for k <= 10 that are printed in `growth10/logs/states.log` for `s47-p20` and `s22_56_a`/`s56-p22` agree.

Files that store the same method in two places are counted twice. It was not checked that the stored methods have the fewest stages, so this is a comparison and not a strict test of the theorem.

## 6. Not checked

- I read the notes completely before I checked the proofs. So the proofs were recomputed line by line, but not found again without knowing them. Only the repairs in Section 2 are new arguments.
- The quoted results [Q] were not proved again: [S2] (checked earlier), Lemmas 1 and 3 of [G9] (Lemma 1 was proved again, Lemma 3 was not), d_9 >= 14, the row bound without an end column, `superlinear/PROOF.md`.
- `rows7.cpp`, `tail2.cpp`, `front7.cpp` and `states.py` were not run again. Their statements were tested with own programs, except the stage by stage test of Lemmas 4 and 5 on stored methods (`states.py`), which was not repeated.
- Section 4, "Seven is reached by functionals for every large k", and Section 9 (open questions, conditional bounds).
- In `eighth_row.cpp` the case e0 = 1 never reaches seven rows, so that part of Lemma 6' rests on the proof by hand. Samples are random, not exhaustive.

## 7. How to reproduce

Laptop, one thread, each run under about one minute. Build the C++ programs outside the repository (`clang++ -O2 -std=c++17`).

    python3 -B cases.py;  python3 -B bounds10.py                                    logs/cases.log, logs/bounds10.log
    python3 -B planes10.py 3 8;  planes10.py 9 10;  planes10.py 6 8 nodet           logs/planes10_*.log
    ./eighth_row P MODE SAMPLES SEED                                                logs/eighth_row.log
    ./tails10 P D MODE [PART NPARTS [nodiag]]                                       logs/tails10.log
    python3 -B data10.py FILE                                                       logs/data10.log

Errors of my own on the way: the first version of `bounds10.py` used "the first stage of R_(k+1) is a beta" only while X = 0 and gave N(2,2) = 14; the first versions of `data10.py` took rounding errors for new directions at a few badly scaled ends (one of them printed "VIOLATION" at order 30, with no gap between accepted and rejected norms), and the conditions for a decided degree were made stricter after that; the first version of `eighth_row.cpp` did not remove the rows excluded by (F2).
