# Check of the sections "Order 12" and "Order 14 and higher" of `writeup/proof/short_proofs.tex`

Date: 2026-12-07. Version checked: 1123 lines, SHA-1 `985efcbf...`. Line numbers refer to it.
Method: every step re-derived by hand from the text alone, then compared with `order12/PROOF_H0.md`, `order12/NOTES.md` Section 2, `checks/order12/` and `checks/order12_h0/`. Constants: `python3 check_constants.py` (exact, sympy, under 1 s; all assertions pass).

## Verdict

**Both sections are correct. No mathematical error and no transcription error was found.** The document compiles without undefined references, and every `\cref`/`\eqref` in the two sections points to the intended statement. The introduction (lines 42-48 and 100) does not yet agree with the new sections.

| Statement | Verdict | Where the hypotheses are used |
|---|---|---|
| lem:hsix | correct | p >= 9 for lem:typezero; lem:sep for rows with 2*3 <= p-1; growth for j <= 4 |
| lem:eight | correct, cases (A), (B), (C) and (A1)-(A3) complete | p >= 10 for lem:sep with 2*5 <= p; lem:opening (p >= 8, dim F_j = j-1 for j <= 4) used in case (A) only |
| The last stage, eq:lobatto | correct | lengths 5+6 = 11; lem:sep with 2*6 <= 12 |
| eq:xeval, polynomial of x, eq:twelvelast | correct | lengths 6+5 = 11; e not in E_5 since 2*5 <= 11; r_6 is orthogonal to F_6, which contains Ax_0 - (JH)(C)eta |
| The 25 pairs | correct | valuation of I is -1; min abs(I) = 0.015318... |
| Remark on other characteristics | correct | see "Constants" |
| lem:seven | correct | lem:eight (p >= 10), growth for 6 <= p-2 |
| lem:noendsix | correct, written out below | p >= 9 for lem:typezero and for lem:sep for rows with 2*4 <= p-1 |
| thm:higher and the table | correct | see "Counts" |

## Complete proof of lem:noendsix

**Claim.** p >= 9, h != 0, no end column. Then dim Fh_6 >= 8.

**Setting** (proof of lem:typezero). After transposing and reversing: A strictly lower triangular, D diagonal with entries d_i, start column z; the columns w(A,D)z span K^n; F_k is the transpose of Fh_k, with A -> J and D -> t; AF_k + DF_k is contained in F_{k+1}; delta = Az - Dz spans F_1. No entry at stage 1 is dropped: all equations between rows hold at all stages.
No end column means (E): lA = 0 and lD = 0 imply l = 0 for a row l. n >= 13, so the stages 1..8 exist. For a row r put nu_k(r) = r D^k z/k!, k >= 0.

**(S)** If r is orthogonal to F_j, then for 0 <= k <= j-1: nu_k(rA) = nu_{k+1}(r) and nu_k(r(D-l)) = (k+1)nu_{k+1}(r) - l nu_k(r). *Proof.* (k+1)AD^k z - D^{k+1}z is in F_{k+1}; for k = 0 it is delta.

**(K)** If r is orthogonal to F_1, rA = 0 and rD = l r, then r = 0. *Proof.* 0 = r delta = -l rz. If l = 0, use (E). Otherwise rz = 0, so r w z = 0 for all words w, and r = 0.

**(R)** For r >= 1, a row u on stages 1..r orthogonal to F_r is 0; so F_r takes all values on stages 1..r. *Proof.* uA and u(D-d_r) live on stages 1..r-1 (no stage if r = 1) and are orthogonal to F_{r-1}; they are 0 by induction. Use (K).

**Dimensions.** lem:typezero (p >= 9) and strict growth give dim F_4, F_5, F_6 >= 5, 6, 7. Suppose dim F_6 = 7. Strict growth gives dim F_5 = 6, dim F_4 = 5, dim F_3 <= 4; also dim F_j >= j and dim F_1 = 1. So dim F_1..F_6 is (A) 1,2,3,5,6,7, (B) 1,2,4,5,6,7 or (C) 1,3,4,5,6,7.

**Step 1.** *If dim F_k = k+1 and dim F_{k+1} = k+2 (k <= 5), F_k restricts isomorphically to stages 1..k+1.* By (R), F_{k+1} takes all values on stages 1..k+1, so its elements vanishing there form a space N with dim N = 1. If 0 != y in F_k vanishes there, N = Ky, and Ay, Dy are in N. A is nilpotent, so Ay = 0, and Dy = l y.
In the original tableau y is a row v in Fh_k with vA = 0, vC a multiple of v, and v eta = 0 (Fh_k is orthogonal to E_0, as k <= p-1). So v annihilates all w eta, and v = 0, a contradiction.
This covers F_5 (6,7) and F_4 (5,6) always, F_3 (4,5) in (B), (C), and F_2 (3,4) in (C). Hence for these j there is a row r_j != 0, unique up to a factor, on stages 1..j+2 and orthogonal to F_j, and its entry at stage j+2 is not 0:
r_5 on 1..7, r_4 on 1..6, r_3 on 1..5 in (B), (C), r_2 on 1..4 in (C). (That F_6 is determined by stages 1..7 is true but is not used below.)

**Step 2.** Let xi = d_7 and a_k = nu_k(r_4), 0 <= k <= 4.

*No two adjacent a_k vanish.* For 0 <= i <= 4 let y_i be D^i z minus the element of F_4 that agrees with it on stages 1..5. y_i is in E_4 with polynomial t^i, and (r_4)_6 (y_i)_6 = i! a_i. If a_i = a_{i+1} = 0 (i <= 3), y_i and y_{i+1} vanish on stages 1..6. Dy_i - y_{i+1} and Dy_{i+1} - (i+2)Ay_{i+1} are in F_5 and vanish on stages 1..6, so they are 0 (Step 1 for F_5).
Then y_{i+1} = Dy_i vanishes where d_j = 0, y_{i+1} = (i+2)D^+A y_{i+1}, and D^+A is nilpotent, so y_{i+1} = 0 with polynomial t^{i+1}. This contradicts lem:sep for rows (2*4 <= p-1).

*Recurrence.* r_5 A = alpha r_4 and r_5(D-xi) = beta r_4 (both live on 1..6 and are orthogonal to F_4), and (alpha,beta) != (0,0) by (K). At stage 6: (r_5)_6 (d_6-d_7) = beta (r_4)_6, so d_6 = d_7 implies beta = 0. By (S) with j = 5, for 0 <= k <= 4: nu_{k+1}(r_5) = alpha a_k and (k+1)nu_{k+1}(r_5) - xi nu_k(r_5) = beta a_k.
If alpha = 0, then beta a_k = 0 for 1 <= k <= 4 with beta != 0, impossible. Scale to alpha = 1 and put theta = beta:

    (1)  (k+1-theta) a_k = xi a_{k-1}  (1 <= k <= 4);      d_6 = d_7 implies theta = 0.

If xi = 0, at most one of a_1..a_4 is not 0, so two adjacent ones vanish, impossible. So xi != 0. If a_k = 0 with k >= 1, then a_{k-1} = 0, impossible. So a_1,...,a_4 != 0 (a_0 may be 0).

**Step 3, cases (B) and (C).** r_4 A = alpha' r_3, r_4(D-d_6) = beta' r_3. alpha' nu_0(r_3) = a_1 != 0, so scale to alpha' = 1. By (S) with j = 4: nu_k(r_3) = a_{k+1} and (k+1-beta')a_{k+1} = d_6 a_k for 0 <= k <= 3. (1) says (k+2-theta)a_{k+1} = xi a_k. So (k+1-beta')xi = (k+2-theta)d_6 for k = 0,...,3 (two values are enough).
Hence d_6 = xi = d_7, beta' = theta-1, theta = 0 by (1), and beta' = -1:

    (2)  r_5 D = xi r_5,   r_4(D-xi) = -r_3,   a_k = const xi^{k+1}/(k+1)!,   nu_k(r_3) = const xi^{k+2}/(k+2)!.

2 nu_2(r_5) = xi^2 r_5 z and nu_2(r_5) = a_1 != 0, so r_5 z != 0, and after scaling r_5 f(D)z = f(xi).

*(C) is impossible.* r_3 A = alpha'' r_2, r_3(D-d_5) = beta'' r_2, alpha'' nu_0(r_2) = nu_1(r_3) != 0, so alpha'' = 1. By (S) with j = 3: (k+1-beta'')nu_{k+1}(r_3) = d_5 nu_k(r_3), k = 0,1,2. By (2) the ratio nu_{k+1}/nu_k is xi/(k+3), so (k+1-beta'')xi = (k+3)d_5 and d_5 = xi.
At stage 5, r_4(D-xi) = -r_3 reads 0 = -(r_3)_5 != 0, a contradiction.

**Step 4, case (A) is impossible.** Here dim F_j = j for j <= 3, and dim F_4 = 5.

*Parts (a)-(e) of the proof of lem:typezero need only this.* (a) is (R). It gives u_j, j <= 3, on stages 1..j+1 from dim F_j = j, with (u_j)_{j+1} != 0, and F_j is determined by stages 1..j. (b) uses u_1, u_2, u_3. (c) uses F_2 on stages 1,2 and F_3 on stages 1,2,3, and lem:sep for rows with 2*2 <= p-1. (d) uses (K) for u_3.
(e) uses the recurrences of u_3 and u_2 only. F_4 enters first in (f), which is not used here. Result, with b_k = nu_k(u_2): (k+2)b_{k+1} = d b_k for k = 0,1, with b_0, d != 0. So d_3 = d_4 = d, u_3 f(D)z = f(d) for deg f <= 3, and u_2 f(D)z = int_0^d f for deg f <= 2. (The formula for u_2 is not stated in (e), but it is what Step 4 of lem:opening gives.)

*Two spaces.* M = rows on stages 1..5 orthogonal to F_3: dimension 5-3 = 2; contains u_3; an element with entry 0 at stage 5 is a multiple of u_3. Rows on stages 1..4 orthogonal to F_2: dimension 4-2 = 2, spanned by u_2 and u_3.
For such a row r, nu_k(u_2) = d^{k+1}/(k+1)! and nu_k(u_3) = d^k/k! show that the numbers q_k(r) = (k+1)! nu_k(r)/d^k, k = 0,1,2, are affine in k (they are d and k+1 for u_2 and u_3), that is q_0-2q_1+q_2 = 0, and they determine r.

*The relation in M.* u_3, r_4 A and r_4(D-d_6) are in M. So l r_4(D-d_6) - m r_4 A = eps u_3 with (l,m) != (0,0). By (S) with j = 4 and a_k = (k+2-theta)a_{k+1}/xi,

    (3)  (g k + e) a_{k+1} = eps d^k/k!  (0 <= k <= 3),   g = l(1-d_6/xi),   e = l - m - l(d_6/xi)(2-theta).

- eps = 0: a_{k+1} != 0, so g = e = 0; l != 0 (else e = -m != 0); d_6 = xi and theta = 0. This is (A3).
- eps != 0: gk+e != 0 for 0 <= k <= 3. Dividing (3) by itself at k-1 and using (1) (a_k != 0 since k >= 1): k xi(gk+e) = d(k+2-theta)(g(k-1)+e) for k = 1,2,3, hence identically in k. If g != 0: xi = d, and {0, -e/g} = {theta-2, 1-e/g} forces e = g, theta = 1: (A1). If g = 0: e != 0, xi = d, theta = 2: (A2).

*(A1)* k a_k = d a_{k-1} for 1 <= k <= 4, so a_k = const d^k/k!, k = 0..4. r_4 A^2 lives on 1..4, is orthogonal to F_2, and nu_k = a_{k+2} (k = 0,1,2). So q_k is proportional to 1/(k+2): 1/2 - 2/3 + 1/4 = 1/12 != 0. Contradiction.

*(A2)* (k-1)a_k = d a_{k-1}: k = 1 gives a_0 = 0, and a_k = const d^{k-1}/(k-1)! for k >= 1. After scaling r_4 f(D)z = f'(d), deg f <= 4. d_6 != d, since d_6 = d = xi = d_7 would give theta = 0. r = r_4(D-d_6)(D-d_5) lives on 1..4 and is orthogonal to F_2. For deg f <= 2, r f(D)z = (2d-d_5-d_6)f(d) + (d-d_5)(d-d_6)f'(d).
For f -> f'(d), q_k = k(k+1)/d = 0, 2/d, 6/d, with second difference 2/d != 0. So d_5 = d and r = (d-d_6)u_3. At stage 4, r has the factor d_4-d_5 = 0, but (u_3)_4 != 0. Contradiction.

*(A3)* d_6 = xi, theta = 0, a_k = const xi^{k+1}/(k+1)!, k = 0..4. Put s = r_4 A in M; nu_k(s) = a_{k+1}, k = 0..3. eps = 0 and e = -l-m = 0 give (4): r_4(D-xi) = -s.
s_5 != 0: otherwise s is a multiple of u_3 and xi/(k+3) = d/(k+1) for k = 0,1,2, so xi = 3d = 2d, impossible. Let rho = xi/d.
 - sA lives on 1..4, is orthogonal to F_2, nu_k = a_{k+2}, so q_k is proportional to rho^k/((k+2)(k+3)): 1/6 - 2rho/12 + rho^2/20 = 0, that is 3rho^2 - 10rho + 10 = 0.
 - s(D-d_5) lives on 1..4, is orthogonal to F_2, nu_k = (k+1)a_{k+2} - d_5 a_{k+1}, so q_k is proportional to rho^k((k+1)xi/((k+2)(k+3)) - d_5/(k+2)): xi(1/6 - rho/3 + 3rho^2/20) = d_5(1/2 - 2rho/3 + rho^2/4).
 - With rho^2 = (10rho-10)/3 both brackets are rho/6 - 1/3. This is not 0, because the quadratic is 2 at rho = 2. So d_5 = xi, and (4) at stage 5 reads 0 = -s_5 != 0. Contradiction.

**Final step.** Only (B) is left, with r_5 f(D)z = f(xi), xi = d_7 != 0. Let v be a row on stages 1..8 orthogonal to F_6. vA and v(D-d_8) live on 1..7 and are orthogonal to F_5: vA = kappa r_5, v(D-d_8) = rho r_5. With n_k = vD^k z: n_{k+1} = (k+1)kappa xi^k and n_{k+1} - d_8 n_k = rho xi^k for 0 <= k <= 5.
k = 1, 2 give 2kappa xi - kappa d_8 = rho xi and 3kappa xi - 2kappa d_8 = rho xi, so kappa(xi-d_8) = 0. If kappa != 0, then d_8 = xi = d_7 and rho = kappa, but at stage 7 v_7(d_7-d_8) = 0 while rho (r_5)_7 != 0. So kappa = 0, then rho = 0, and v = 0 by (K).
Hence F_6 takes all values on eight stages, and dim F_6 >= 8, contradicting dim F_6 = 7. QED

The text agrees with this in every index, range and constant. It also agrees with Lemma E of `checks/order12_h0/CHECK_H0.md`; that check includes an exhaustive test of the case analysis over small fields, which I read but did not rerun.

## Constants (exact, `check_constants.py`)

- Second differences 1/30 (lem:eight) and 1/12 (lem:noendsix) in (A1); 2/c in (A2); both quadratics (discriminants -4 and -20); both pairs of brackets, with common values rho/10 - 1/6 and rho/6 - 1/3; gamma and mu; the identity in k for k = 2,3,4 and for k = 1,2,3.
- G = tL' is the unique solution. L' is proportional to R(2t-1). R(y) - R(zeta') = (y-zeta') * quotient.
- I - (33/5)(1+zeta')(1+zeta^5) has 5-integral coefficients. The product over the 25 pairs has 5-adic valuation -25.
- The product over the 25 pairs is, up to sign, 2^38 7^6 283^2 293^2 11369^2 58913 / (3^32 5^25 11^15); it agrees with the 25 numerical values. The pairs with xi = xi' contribute 283^2 and no other prime above 11.
- Modulo 283 all solutions over the algebraic closure have xi = xi' (Groebner basis modulo 283), R has distinct zeros and xi != 0, so H(xi) != 0 and 0 = r_6 x excludes them. Modulo 293, 11369 and 58913 there are solutions, all with xi != xi'.
- `order12/PROOF_H0.md`, Section 6, gives this product with 3^18 and 11^35. That is the resultant without division by 33^50, not the product itself. The primes above 11 and the document are not affected.

## Counts in thm:higher (q >= 7, dim E_q >= 2q+2)

| Case | additional dimensions | total |
|---|---|---|
| p = 2q, h != 0 | dim Fh_{q-1} >= 6+(q-6) = q | 3q+2 |
| p = 2q, h = 0, q >= 8 | dim Fh_{q-1} >= q (q-1 >= 7) | 3q+2 |
| p = 14, h = 0 | dim Fh_6 >= 6 | 22 |
| p = 2q+1, h = 0 | 1 + (q+1) | 3q+4 |
| p = 2q+1, h != 0, end column | 1 + 6+(q-5) | 3q+4 |
| p = 2q+1, no end column | 8+(q-6) = q+2 | 3q+4 |

All lengths are p-1, and lem:end (c) is used with 2q = p-1. All table entries are correct.

## Points that need a change outside the two sections

1. Lines 42-48: the table gives only ceil(3p/2) for p >= 12, with a reference to sec:general. It should include 19 for p = 12 (sec:twelve), 22 for p = 14 and ceil(3p/2)+2 for p >= 15 (sec:higher).
2. Line 100: "From order 11 on the details of the last step are not needed" is true for thm:general but not for order 12.

## Suggestions on presentation (nothing is wrong)

1. Line 1051: say that r_{j+1} and u_{j+1} also become r_j and u_j, and that eq:shift now holds for 0 <= k <= j-1 (k = 0 uses Az-Dz in F_1). "Unchanged" hides this. Say that no entry at stage 1 is dropped here.
2. Line 1065: the formula for u_2 is not stated in part (e) of lem:typezero. Either add it there or write "Step 4 of lem:opening also gives".
3. Line 1056: "Then F_6 restricts isomorphically to stages 1..7" is not used; it can be deleted.
4. Line 1055: give the reason why the row annihilates eta: Fh_k is orthogonal to E_0.
5. Line 1080: name the contradiction: d_8 = xi = d_7, at stage 7.
6. Line 965: one sentence of derivation would help: v - b psi(C) is in Fh_6, so vx = b psi(C)x, and this is the reflected formula for f(t) = psi(1-t).
7. Line 1002: recall the two properties of the valuation that are used: numbers with v >= 0 form a ring, and v(1+a) = 0 if v(a) > 0.
8. Letters. The valuation "v" (roman) and the row v (line 965) occur in the same subsection; ord_5 would avoid this. In the proof of lem:eight, lambda is the shift in eq:shift and a coefficient in Step 4. The row s in (A3) has the letter used for the number of stages in the first sections.
9. Line 809: "so the first row of A is zero" holds in any case. What the normalization gives is d_1 = 0.
10. "u = 0 as in lem:prefix" is used at lines 851, 865 and 1038. A separate statement would help: a row on stages >= 2, orthogonal to F_2, with uA = 0 (at stages >= 2) and uC = lambda u, is zero.
11. Line 1104: the diagonal form of C is used in one more way, the change of basis in lem:hsix (an end column is supported on stages with node 1).
