# General lemmas from the order-11 task (2026-12-07)

Complete proofs: `order11/PROOF.md`. Status: proved there by hand; not yet checked by anyone else when this was written (corrected 2026-12-11: `PROOF.md` was checked in `../checks/order11/CHECK_ORDER11.md`, FINDINGS 42).
Notation of `cat10_theory/NOTES.md`; Y = I - C, h_1 = bA - bY, T_k = span{b w : |w| <= k}, F'_k = rows of T_k whose exact weight is 0
(defined without assuming D(1)). F'_1 = <h_1>. F'_k kills E_l when k + l <= p - 1.

1. **Use F'_k, not V_{k-1}.** The surplus lemma holds for the rows too. In case D (h_1 = 0): dim F'_k >= k-1, and dim F'_5 >= 5.
   F'_q kills E_q and e_s, and e_s is not in E_q (p = 2q+1). So s >= dim E_q + 1 + dim F'_q. At p = 11 this is 11 + 1 + 5 = 17: case D is excluded at (11,16) by counting.
   At p = 9 it is 8 + 1 + 3 = 12: **no contradiction at (9,12)**, but equality: dim F_4 = dim F'_4 = 3, ann(F'_4) = E_4 + <e_12>, ann(F_4) = T_4 + <e_1^T>.
2. **Case N (h_1 != 0): dim F'_4 >= 5**, unless some column u != 0 has Au = 0, Cu = u. Such a u is killed by every F'_k and is not in E_q (p = 2q+1).
   So in case N at p = 9: s >= 8 + 5 or s >= 8 + 1 + 4, that is **s >= 13. Case N does not occur at (9,12).** At p = 11 the same gives s >= 17.
   (PROOF.md, Theorem 2: one proof for both cases and for all weights (1-t)^m.)
3. **Minimal realizations.** Replace the tableau by a subquotient K^s -> E_inf / (kernel of T_inf). A stays strictly triangular and C diagonal in an adapted
   eigenbasis, all word conditions stay, and both sides become irreducible at once. No redundant-stage lemma is needed (PROOF.md, Section 1).
4. **Result: s >= ceil(3p/2) for all p >= 11**, all weights (1-t)^m, also without c = A1 (PROOF.md, Theorem 1). Cat(11,16) is empty.
