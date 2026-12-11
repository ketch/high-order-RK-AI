# Lemmas from order 8 that may help at orders 9 and 11

Status: proved by hand (2026-12-07); full proofs in `PROOF.md` (same directory). Not yet checked by anyone else when this was written (corrected 2026-12-11: `PROOF.md` was checked in `../checks/order8/CHECK_ORDER8.md`, FINDINGS 39).
Notation as in `cat10_theory/NOTES.md`: datum (A, C, eta, b), S_k, E_k, F_k; T_k, F'_k for the rows; J* f = int_t^1 f.

1. **Minimality replaces irreducibility arguments.** Work with data (A, C, eta, b) (A strictly lower triangular, C diagonal, eta arbitrary) instead of tableaux.
   If s is minimal among data satisfying the conditions, the words w eta span K^s and the rows b w span the dual: restrict to the span of the w eta, or divide by
   {x : b w x = 0 for all w}, and use a C-eigenbasis adapted to the flag. So eta_1 != 0, b_s != 0, and the point *and its reflection* are irreducible at once. (No N = 0 argument.)
2. **Growth holds on both sides without irreducibility.** dim F_k >= k-1 + [A eta != C eta], dim F'_k >= k-1 + [bA != b(I-C)], for 1 <= k <= p-2.
   The V_j of the count can be replaced by F'_{j+1}. (F'_k kills E_{p-1-k}.)
3. **Moment alternatives on q+1 stages, q >= 4.** Let the datum be irreducible and let v be a row on stages 1..q+1 that kills F_q, with M_k = v C^k eta, k = 1..q. Then one of
   (o) M_2 = ... = M_q = 0; (i) M_3 = ... = M_q = 0; (ii) M_2 = ... = M_{q-1} = 0; (iii) M_{k+1} = c M_k for k = 1..q-1, with c = c_{q+1} = c_q != 0.
   **For q >= 5, (iii) is impossible.** No assumption on dim F_k. (For q = 5 this says: a row on six stages that kills F_5 has at most one nonzero moment among M_2..M_5, at k = 2 or k = 5.)
4. **Use v A x = 0 directly.** If v is on stages 1..r and x on stages > r-1, then v A x = 0, i.e. <om Jg> = 0, if the lengths allow it. No statement "T_{q+1} = annihilator of F_q" is needed.
5. Result: for q >= 4 there is no datum of order 2q with 3q-2 stages (all weights (1-t)^m, also without c = A1). This contains (8,10), and gives ceil(3p/2)-1 at all even p >= 8
   without the degree-five surplus lemma.

**Odd order p = 2q+1, s = 3q, case bA = b(I-C)** (so (9,12) for q = 4): dim T_q >= 2q and dim E_q >= 2q by item 2. So there is v != 0 in T_q on stages 1..q+1, and it kills F_q (q+q = p-1): item 3 applies to v,
and to its mirror image x in E_q on the last q+1 stages. The weight is om = (1-t)kap with deg kap <= q-1, one degree more than at even order, so (o) can occur and (i)-(iii) leave one more parameter.
Further pairings: elements of T_{q-1} (dimension >= 2q-2) on stages 1..q+3 against x. I have not pursued this.
