# Independent check of `realization/order13/PROOF.md` (order 13 needs at least 21 stages)

Date: 2026-12-07. Every step was derived again by hand from the definitions in `writeup/proof/short_proofs.tex` before the author's scripts were opened. Notation as in `PROOF.md`.

## Verdict

**The proof is correct, given the quoted lemmas. I found no error and no gap that needs a repair**, neither in the proof for ordered fields (Sections 1-3) nor in the extension to all fields of characteristic 0 (Section 4).
I checked that the quoted lemmas (lem:typezero, lem:hsix, lem:eight, lem:noendsix = Lemma E, and Lemma 1 / Proposition 3 of `PROOF_H0.md`) are applied within their hypotheses. I did not check their proofs.

One simplification removes a point the author was worried about: the multiple of e in the column y is not needed (Section 3 below).

## 1. Step by step

| Step | Verdict | What was checked |
|---|---|---|
| n = 20 forces h = 0 | correct | A 20-stage tableau is minimal, since n >= 20. dim E_6 = 7 + dim F_6 needs 12 <= 13; Fh_6 is orthogonal to E_6 (12 <= 12); an end column is not in E_6 (12 <= 12). h != 0: 13+1+7 and 13+8, both 21. lem:hsix and lem:noendsix need p >= 9, Growth from 5 to 6 needs 5 <= p-2. |
| dim F_6 = dim Fh_6 = 6 | correct | 20 >= 7 + dim F_6 + 1 + dim Fh_6, both >= 6 |
| dim F_5 = 5, F_4 = 4, same for Fh | correct | Proposition 3 (p >= 10, n minimal), and the reflection, which is available because h = 0 and is again minimal |
| reflected statement (2) | correct | i -> 21-i: stages 2..8 -> 13..19, stages 2..5 -> 16..19. The reflected node is 1-x', so it is not 0 exactly when x' != 1; P(0) = 0 becomes psi(1) = 0. |
| y exists | correct | dim (E_5 + Ke) = 12, 11 conditions |
| H != 0, G = theta^2 T | correct | The polynomial is well defined in E_5 (10 <= 13). V(y_0) and V(Ay_0) use only that V annihilates F_6 (y_0 in E_5, Ay_0 in E_6), not the order conditions. The two conditions at x are independent for x != 0 (a minor is -x^4/6), so deg T <= 2 and there are exactly 3 parameters. |
| v exists, om = (sigma^3)'' | correct | dim Eh_4 = 5+4 = 9 (8 <= 12), 8 conditions. om(1) = 0 from stage 20. vX, vAX, vA^2X use rows in Eh_4, Eh_5, Eh_6 and that X annihilates Fh_6. The four conditions on om have rank 4 for x' != 1 (a minor is (x'-1)^9/720). |
| v A^2 y = v A^3 y = v C A^2 y = 0 | correct | v on 1..12; A^2y on 13..20. These use the order conditions: 4+7, 4+8, 4+8 <= 12. |
| integrations by parts | correct | Boundary terms vanish because Sigma(1) = Sigma'(1) = 0 and JG(0) = J^2G(0) = G(0) = 0. Also checked by applying J literally, without integrating by parts. |
| sigma', sigma, t sigma' span P_2 | correct | determinant ±(1-x')^2. No case is special: x = x', x = 1, x' = 0, x+x' = 1 and nodes outside [0,1] are never divided by. |
| ordered fields | correct | The Gram matrix of 1,...,t^m on [0,1] is rational and positive definite, so it is diagonal with positive rational entries after a rational change of basis. sigma theta T != 0. |
| (E1) | correct | The polynomial of z is const (theta^3)'' (reflected sigma is -theta). A^4z on 13..20, length 4+4+4 = 12. |
| (E2) | correct | dim Ann(Fh_6) = 14 = dim (E_6 + Ke); length 6+6 = 12; VX = 0 by supports; V x_0 = x Q(x) uses that V annihilates F_6, and x != 0. |
| (E3) | correct | T != 0 is in the kernel of the Gram matrix |
| symmetric form | correct | recomputed; all three printed polynomials agree (factors 1/3843840, 21/32, 1/283545648562176000) |
| reduction to algebraic numbers | correct | A common zero (S,q) in K, algebraic or not, makes the ideal of (E1)-(E3) in Q[S,q] proper. By the Nullstellensatz there is then a zero over the algebraic closure of Q, where the 13-adic valuation extends. No valuation on K is needed. |
| 13-adic cases 1-4 | correct | All inequalities done by hand, monomial by monomial, including S = 0 or q = 0 (valuation infinity; S = 0 can occur only in case 3, where tau = 0 is covered, and q = 0 is in case 1). Residues mod 13: (E2) 9tau^2-9tau+7, (E3) tau^2-2tau+8 in weight 4; 5544 = 6, 63360 = 11, 34848 = 8. |

Machine cross-check of the cases: the points (v(S), v(q)), both finite, where each of the three equations has at least two terms of least valuation are (-2,-1), (-1,-1/2), (-2/3,-1/3). They are excluded by the residues in (E3) (case 4), (E2) (case 4) and (E2), (E3) (case 3).

## 2. Certificate over Q

`algebra.py` eliminates S with (E1), 13(11q+3) S = -(5 + 13(33q^3+11q^2+3q)); the right side is not 0 at q = -3/11. This gives p_2, p_3 in Q[q] of degrees 7 and 9. It computes U, V in Q[q] (degrees 8, 6) and verifies **U p_2 + V p_3 = 1 exactly over Q**. This is independent of the 13-adic argument.
The resultant is ± 2^93 3^9 5^10 7^6 11^21 13^19 113647, as stated by the author. The Groebner basis over Q in (S,q) is {1}. The author's remark about the primes above 13 is also correct: there the leading coefficients of p_2, p_3 are units, and 11q+3 = 0 is not a solution.

## 3. Shorter proof

**The end column is not needed for y.** dim E_5 = 11, so E_5 itself contains y != 0 that vanishes on stages 1..10 (10 conditions). Stage 20 may be nonzero: Vy = VAy = 0 and vA^2y = vA^3y = vCA^2y = 0 hold as before. If H = 0, then y is in F_5 and vanishes on stages 2..6, so y = 0. So y_0, nu and the facts Ae = 0, Ve = 0, e not in E_5 can be deleted in Sections 2 and 3.
The end column is then used only in the count, for om(1) = 0, and in (E2). The proof for ordered fields takes about ten lines after the count.

For general K I see no way to drop one of the three equations in the present form: any two of them have common zeros. The Bezout identity could replace the 13-adic argument, but that would replace a hand proof by a computation.
More equations are available but not needed: with the reflected row yh in Eh_5 on stages 1..10, yh w y = 0 for all words w with |w| <= 2 (5+2+5 = 12).

## 4. Tests

- `python3 algebra.py` (1 s): Sections 1 and 2 above. Shares no code with `order13/`.
- `python3 structure.py` (1 s), own linear algebra:
  - *Order 9, 12 stages, field with 139^2 elements.* Here the whole argument has an analogue on one object, not only Sections 2 and 3: V on 2..5, X on 8..11, y in E_4 on 8..12 **without a multiple of e**, v in Eh_3 on 1..7, z in E_3 on 6..12, and the analogues of (1), (2), (E1), (E2), (E3). All hold. Control: for a word one letter too long the support still gives 0 but the integral is not 0.
  - At order 9 the analogues of (E2) and (E3) are the same polynomial up to a factor, and with (E1) they have common zeros in characteristic 0. So this object tests the structure, not the final elimination. (I first expected the unit ideal there; that expectation was wrong.) At order 13 the three polynomials are different and Section 2 settles the question.
  - *Three openings with dim F_6 = 6* (generator from `order12/h0_openings.py`, modulo a large prime): the words of length <= 5 that vanish on stages 1..8 have exactly the polynomials (theta^2 P_2)', and those of length <= 4 exactly the multiples of (theta^3)''.
- The author's `check_algebra.py` and `test_structure.py` run without failure and print what `PROOF.md` states.
- Not tested: the complete argument on an object with dim F_6 = dim Fh_6 = 6. None is known.

## 5. Minor remarks on the text

1. State that v(0) = infinity, and say "Nullstellensatz" where the common zero is moved to the algebraic closure of Q.
2. A, v, and (in case 1-4) B, are reused with a new meaning; use other letters in the final version.
3. If this goes into `short_proofs.tex`: lem:eight as stated there does not say that dim F_4 = 4, nor that F_5 and F_4 are determined by stages 2..6 and 2..5. These are in its proof (only case (B) remains; Step 1) and must be added to the statement, since both are used here.
4. The remark "Relation to the suggested route" (r_7, y_7) was not checked; nothing depends on it.

## 6. Other orders (remark only; counts by hand, nothing further tried)

- *Order 14, 22 stages.* The count again forces h = 0, dim F_7 = 8, dim Fh_6 = 6 and, by reflection, dim F_6 = 6, so lem:eight applies at both ends, and y and v exist with the same polynomials. But v now lives on stages 1..14 and y on 11..22, so four factors A are needed and only vA^4y = 0 (4+4+5 = 13) is available: one equation, <sigma^3 J(theta^2 T)> = 0, instead of three. A column in E_6 on stages 13..22 gives three equations <sigma^2 G r> = 0, r in P_2, but for a G of degree 7 that need not have the factor theta^2. So there is no immediate contradiction. This is the most natural next case.
- *Order 12, 19 stages.* One dimension is spare, so neither h = 0 nor dim F_6 = dim Fh_6 = 6 is forced. The method could at most treat a subcase.
- *Order 15, 25 stages.* h != 0 is not excluded by the count, and dim F_6 may be 7, so lem:eight is not available in general.
