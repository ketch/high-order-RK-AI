# Order 16 with 29 stages: a reduction to one end, and the exclusion of type B

Date: 2026-12-08. **Nonexistence of 29 stages is NOT proved in this file; it is proved in `../order16_29b/NOTES.md`, which uses Proposition 1 below.** Not formalized.
**Checked by a separate agent in `../../checks/order16_end/CHECK.md`: Proposition 1 and Theorem 2 are correct** over every field of characteristic 0. That file proves the facts that are quoted below for the first ten stages, gives a proof of equation (E) without exceptional values, and shows that the remaining cases cannot be closed without K (the methods of orders 20 to 23 have d_8 = 11 at the right end). The rest of this file is not checked. Some notes that it refers to are not in the repository.
1. [P] With 29 stages, *each* end alone must have dim F_5, ..., F_8 = 5, 7, 9, 11, and its rows of order 8 must kill the polynomial K (Section 2). So it is enough to exclude such an end; no pair of ends and no
 products of defects are needed. This would give the bound 30 already for linear problems y' = M(t)y.
2. [P]+[X], with quoted facts listed in Section 3: **an end of type B (the main case) with dim F_7 = 9 has dim F_8 >= 12** (Theorem 2). The proof is by hand, does not use K, the states or the order p, and does not use products.
3. Open: ends of type A, ends gamma, dim F_4 = 4, type B with a degenerate plane U (Section 5). Enumerations modulo 17 primes by earlier notes find no such end in characteristic 0 [M], which is evidence and not a proof.
4. The inequalities for the support of u (`../order14_idea/`) give zeta_6 >= 2 and nothing for a small support (Section 6). I found no way into that case and did not need it for 1 and 2.

Labels: [P] proved by hand here; [X] exact over Q; [M] modulo a prime; [N] numerical; [Q] quoted; [C] heuristic.
[SP] = `writeup/proof/short_proofs.tex`; [N5] = `../order14_proof5/NOTES.md`; [O30] = `../order16_30/NOTES.md`; [O30b] = `../order16_30b/NOTES.md`.

## 1. Notation

A, C = diag(c_i), b, E_k, F_k, hat-E_k, hat-F_k: [SP]. d_k = dim F_k. P_k: polynomials of degree <= k; V_k = tP_(k-1); J: integral from 0; <f>: integral over [0,1]. f(c): the column (f(c_i)).
*Pivot* of a space of columns: a stage where some column of the space has its first nonzero entry. Rows are compared at stages >= 2.
R_k(m): rows on the stages 2..m orthogonal to F_k; R_kA and R_kC are in R_(k-1). Such a row r acts on V_k by f -> r f(c). R_k(m) is *faithful* if only the row 0 acts as 0.
U_k(m): the polynomials in V_k killed by R_k(m), that is, the polynomials of the columns of E_k that vanish on 1..m. dim U_k(m) = k - dim R_k(m) if R_k(m) is faithful.
Z = A^2-CA+AC. Since J^2-tJ+Jt = 0, Z maps a column of E_k to a column of F_(k+2), and for r in R_k the row rZ is in R_(k-2) and acts as 0.
(K0) [SP, fact (b) before lem:onestep]: a row r orthogonal to F_2 with rA = 0, rC = la r is 0.
(Fa) [Q, N5, Section 3; proof reread]: if R_(k-1)(m-1) is faithful, so is R_k(m).
K = tL(t), L of degree 7 orthogonal to P_6 for the weight t(1-t), L(1) = 1.
States of the first nine stages if dim F_4 = 3 ([N5], Section 3): openings I, II, then alpha, beta or gamma. *Type B:* U_5(11) = 0; *type A:* U_5(11) != 0. U = U_6(12).

## 2. What is forced with 29 stages

**Proposition 1 [P].** For a method of order 16 with 29 stages (also for linear problems only):
(a) bA = b(1-C), c_29 = 1, b_29 != 0; d_5, d_6, d_7, d_8 = 5, 7, 9, 11, and the same for hat-F_5, ..., hat-F_8; dim E_8 = 20; E_8 = Ann(hat-F_7).
(b) The unit column e_29 is in E_8, with polynomial 72 b_29 K.
(c) Every row on the stages 2..28 that is orthogonal to F_8 kills K(c). The same holds for the reflected method.

*Proof.* (a) 29 >= 9+d_8+dim hat-F_7 >= 9+11+9 ([SP], proof of thm:higher). If bA != b(1-C), then dim hat-F_5 >= 6 (`realization/order12/NOTES.md`, Section 2; reread), so dim hat-F_7 >= 10 and n >= 30. So the reflection applies, and the count for the reflected method gives hat-F_8.
(b) As in `CHECK.md`, Section 3. (c) e_29 - 72 b_29 K(c) is in F_8. A row r on 2..28 orthogonal to F_8 kills it and kills e_29. QED

*dim F_4* is 3 or 4 at each end; the count does not decide it.

**Cases of order 14 that carry over.** With dim F_4 = 3: the openings I, II and the states alpha, beta, gamma (they concern the first nine stages only). X/Y for d = Ac-c^2/2 (from the first four stages). X1, X2, X3 can be defined in the same way.
Case Y with opening I: the argument of `../order14_proof11/NOTES.md`, Section 3 needs Fn_4 = F_4, which was derived there from the dimensions 5, 7, 9; I did not redo it for order 16. The exclusion of gamma and of dim F_4 = 4 in [N5] uses the polynomial K of order 14 and both ends; **it does not carry over.**
Corollary 3 (b) of `../order14_idea/NOTES.md` does not carry over, because L(1/2) = 0 at order 16.

**This reduction explains why order 16 is easier than order 14 here.** At order 14 each end with K exists in a one-parameter family [Q], and one has to exclude pairs. At order 16 one end is already overdetermined ([O30], Section 5: by one [C]). The existing notes treat this end only as one half of a method with 30 stages; at 29 stages both ends are of this kind.

## 3. Theorem 2 and its hypotheses

**Theorem 2 [P]+[X].** *Let one end of a method satisfy dim F_4 = 3, d_5, d_6, d_7 = 5, 7, 9, have the state I alpha, I beta, II alpha or II beta, and be of type B with dim(U+JU+tU) = 5. Then d_8 >= 12.*

Used for the first ten stages [Q, N5, Sections 3, 4]: Piv F_6 = {2..8}, Piv F_7 = {2..10}, R_5(9) is faithful. So R_6(9) is spanned by one row rho (entry at stage 9 not 0), acting as a functional N on V_6; dim U_5(9) = 2; dim R_6(12) = 4; M := R_7(12) has dimension 2; R_7(9) = 0.
By type B, R_5(11) (dimension 5) is faithful on V_5; by (Fa) R_6(12) and R_7(13) are faithful.

**Equation (E) [X].** *There is no row phi in R_7(12), phi != 0, with phi A = g rho and phi (C-la) = n1 rho for numbers g != 0, la, n1.*
With g = 1 the action on t^i gives (i+1-n1) N(t^i) = la i N(t^(i-1)) for i = 2..6. This is the equation of [N5], Section 4, for a stage 10 of order 7. I recomputed it:
- I alpha, I beta: no solution; II alpha: no solution if 6k^2-15k+10 != 0 (`sprime.py`; unit c_4 = c_5 = 1, k = c_6 = c_7).
- II beta, y = c_8 = c_9 (`sprime2b.py`, `sprime2c.py`): the only solutions are la = y, n1 = 1, and y = 1/2, 18k^3-39k^2+25k-3 = 0. In the first, phi(C-y) = rho, which is impossible at stage 9, because c_9 = y and rho is not 0 there. The second has N(Jq) = 0, so it is a state gamma.
- Not recomputed, quoted from [N5]: 6k^2-15k+10 = 0 and 2y^2-6y+5 = 0 (not real), and coinciding or zero nodes y in {0,1,k}.

## 4. Proof of Theorem 2

Suppose d_8 = 11 (d_8 >= 11 by [SP], lem:two).

*Step 0. If m is in M, or more generally in R_7(12), and mA = 0, then m = 0.* m kills JV_6, so it acts as a multiple of f'(0). Then mC acts as 0 on V_6, so mC = 0 (R_6(12) is faithful), and (K0) applies.

*Step 1. The block B = {10,11,12}.* Let A_b, C_b be the parts of A, C on B. For a column v of E_5 that vanishes on 1..9, Zv is in F_7 and vanishes on 1..10, so Zv = 0. By type B these columns take all values at stages 10, 11. So A_b^2 = C_bA_b-A_bC_b.
If a_11,10 != 0, then c_10 = c_11; if a_12,11 != 0, then c_11 = c_12; if both are not 0, the entry (12,10) gives a contradiction. Hence A_b^2 = 0 and A_bC_b = C_bA_b, and A_b = ga de (column times row) has rank at most 1, with C_b ga = x ga, de C_b = x de, de ga = 0.

*Step 2. The rows of M.* For m in M, the part of mA on B is (m ga) de, and mA is in R_6(11). If m ga = 0 for all m in M, then MA consists of multiples of rho, and Step 0 gives a contradiction. So there is phi in M, unique up to a factor, with phi ga = 0, and phi A = g rho, g != 0 by Step 0. Scale: phi A = rho.
If the part phi_b of phi on B satisfied phi_b C_b = la phi_b, then phi(C-la) would be in R_6(9), against (E). So the nodes on B are x, x, w with w != x. Name the stages i < j (node x) and z (node w). Then ga is a multiple of e_j, de of e_i, phi_j = 0, **phi_i != 0 and phi_z != 0**.

*Step 3. Piv F_8 = {2..12}.* Stage 11 is a pivot of F_8 by (K0). Suppose stage 12 is not. Then there is f in R_8(12) ending at 12, and R_7(11) is spanned by one row psi ending at 11. fA = l psi, f(C-y) = m psi with y = c_12. fZ is in R_6(11) and acts as 0, so it is 0: l psi(C-y)+(l-m) psi A = 0.
l = 0 gives m psi A = 0, so m = 0 and f = 0. So l = 1. The entry at 11 gives c_11 = y; then f(C-y) is 0 at stage 11, so m = 0 and psi(C-y) = -psi A. If a_11,10 != 0, then c_10 = c_11 = y, and the entry at 10 is a contradiction. So a_11,10 = 0, psi A = g rho, psi(C-y) = -g rho, against (E).

*Step 4. Stage 13.* Now R_8(13) is spanned by a row f ending at 13, and R_7(13) is spanned by M and f. Let y = c_13. fA = l and f(C-y) = m are in M, and **m is 0 at every stage with node y**. fZ = l(C-y)+(l-m)A is in R_6(12) and acts as 0, so

    l(C-y)+(l-m)A = 0.                                                                  (1)

If l = 0, then mA = 0, m = 0, f = 0. So l != 0. The entries of (1) at z, j, i are l_z(w-y) = 0, l_j(x-y) = 0, l_i(x-y)+((l-m)ga) de_i = 0.
If y = x, then m_j = 0, so m ga = 0, so l ga = 0, so l is a multiple of phi, and l_z(w-x) = 0 contradicts phi_z != 0. So y != x, l_j = 0, l is a multiple of phi, and phi_z != 0 gives **y = w**. Scale f such that fA = phi. Since y = w, **m_z = 0**.

*Step 5. R_6(13) is faithful.* Its dimension is 5, so otherwise dim U_6(13) >= 2, that is, U_6(13) = U. The columns of U then vanish on 1..13, and U+JU+tU is contained in U_7(13), of dimension 7-3 = 4 because R_7(13) is faithful. This contradicts dim(U+JU+tU) = 5.

*Step 6. Stage 14.* Let f' in R_8(14) end at 14 and be 0 at 13, y' = c_14. Then f'A = a f+l', f'(C-y') = m' with l', m' in M (f'(C-y') is 0 at 13 and 14). Compute

    f'Z = a(w-y') f + l'(C-y')+(l'-m')A + a(phi+m).

It is in R_6(13) and acts as 0, so it is 0; f ends at 13 and the rest before, so a(w-y') = 0.
If a = 0, then (1) holds for f', l', m', so as in Step 4 y' = w and l' = s phi. The row g = f'-sf satisfies gA = 0, gC = wg+(m'-sm), and gZ = -(m'-sm)A = 0. By Step 0 m' = sm, and g = 0 by (K0), a contradiction.
If a != 0, then y' = w. The entry at stage z (node w) is l'_z(w-w)+((l'-m')ga) de_z+a(phi_z+m_z) = a phi_z, because de_z = 0 and m_z = 0. It is not 0. **Contradiction.** QED

*Why it works:* after a block of type B the next rows are forced to repeat the node w, and C would need a Jordan block there. This is the argument of [SP], lem:two, one level higher.

**Control [M]** (`level2.py`, `logs/level2_61.log`). For random states modulo 61 all coupled blocks (x,w) were listed and the action of C on the two functionals of stages 13, 14 that A maps to M was computed from the functionals, without the proof above.
In all 22 cases its eigenvalues are x and w, as the rows predict (phi belongs to w). **Controls against known methods [N]:** the stored methods have d_7 = 10 at the left end; at the right end the order 14, 15, 16 methods (25, 28, 31 stages) have dimensions 5, 7, 9 and then 13, 13, 12. So Theorem 2 excludes none of them.

## 5. What is missing for order 16 with 29 stages

By Proposition 1 and Theorem 2 **both** ends must be in this list:

| end | status |
|---|---|
| type A over I alpha, I beta, II alpha, II beta | open. With K overdetermined by two [C, O30]. Contains "kind A" of [O30b], excluded there [X] |
| gamma (stage 10 may have order 7) | open. "Kind B" of [O30b] has its orders, 6, 7, 6, 7 at stages 9 to 12; excluded there [X] |
| dim F_4 = 4 | open. No such end modulo the primes 19 to 53 [M, O30b] |
| type B with dim(U+JU+tU) <= 4 | open; isolated points at most are expected [C] |

[O30b], Section 2, enumerated all ends with (d_7,d_8) = (9,11) that kill K for the 17 primes 17 <= q <= 83 (dim F_4 = 3): only kinds A and B occur. Theorem 2 agrees with this: neither kind is in its scope.
**Consequence for the other notes.** An uncoupled second block after type B is impossible without K too, so the openings "with d_8 = 11 without K in a family with two parameters" of [O30], Section 6 (order 17 with 34 stages) do not exist, if dim(U+JU+tU) = 5. This settles the doubt raised in [O30b], Section 5.
Theorem 2 holds for every order p >= 16 for which the quoted facts hold (they need only words of length <= 8 at this end). If the table above were closed without using K, d_8 >= 12 would hold for all methods, and the general bounds 5q-11, 5q-8 would increase. I did not work this out.

**Next step that I recommend:** type A with the same method (rows, Z, diagonal C). There R_6(12) is in general not faithful, so (1) holds only up to a row that acts as 0. K can be used: a row g in R_8(m), m < 29, with gA = 0 acts as a multiple of f'(0), and K'(0) = L(0) is not 0, so g acts as 0.

## 6. The support of u

- Forced at 29 stages if d is nonzero at stage 2 only: u_29 = 0, zeta_6 >= 2; if b*u = 0 also zeta_7 >= 3, zeta_8 >= 4 (`CHECK.md`, Section 3). All are satisfied easily when the support of u is small (zeta_6 = 8 to 12 in the stored methods).
- The general form (Remark 1 of `../order14_idea/NOTES.md`) is an equality in all stored methods, with their own dimensions, for every k tested. So this family of inequalities cannot exclude a small support by itself.
- I found no argument that bounds the support of u from below or above. In Theorem 2 the support plays no role.

## 7. Errors made on the way, jobs

- `sprime.py` did not finish the state II beta within 55 s; replaced by the divided-difference form in `sprime2b.py`, `sprime2c.py`. In `sprime2b.py` the factor of degree 5 common to E2 and E3 is the denominator of la and gives spurious solutions; `sprime2c.py` separates them. The point k^2-3k+1 = 0, y = k+1 is the case la = y, n1 = 1.
- `level2.py` also lists blocks with one fixed x and every w. They belong to type A (U is generated by one polynomial) and are left out of the control.
- No job was started on the workstation: the team was using 42 cores, above its limit of 32. So no Singular was available, and type A was not attempted by elimination. No command was refused.

## 8. Programs (laptop, python3 with sympy; each under 1 minute)

    poly_check.py, ineq_check.py      see CHECK.md
    sprime.py, sprime2b.py, sprime2c.py                 logs/sprime*.log       equation (E)
    level2.py 61 600 3                                  logs/level2_61.log     control of Section 4
