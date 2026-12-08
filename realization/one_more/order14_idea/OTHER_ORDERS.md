# Theorem 1 of NOTES.md at other orders

Supervisor, 2026-12-08. A count by hand. Checked by one agent, with Lemma 2 and Theorem 1 of `NOTES.md`, in
`../order16_29/CHECK.md`; the range of k below is corrected after that check. Notation as in `NOTES.md`.

Let p = 2q with n = 5q-11+m stages, or p = 2q+1 with n = 5q-8+m stages (m = 0: the proved lower bound).
Assume that d = Ac - c^2/2 is nonzero only at stage 2, and u = Ad is not 0. Use dim F_j, dim hat-F_j >= 2j-5 for
j >= 4 ([SP], growth by at least two). Let 7 <= k and q < k <= min(p-5, q+3)
(for larger k the dimension of E_(k-3) used below is not proved).

- As in Lemma 2: dim Fn_k <= n - (2(p-1-k)-5) - (p+1-k) = 3k-q-5+m (for both parities).
- d and u*E_(k-3) lie in Fn_k and vanish on Pi; their dimension is at least 3k-12 - zeta_(k-3).
- So the restriction of Fn_k to Pi has dimension at most **zeta_(k-3) - (q-7) + m**.

For q = 7, m = 0 this is Theorem 1 for k = 8, 9. Larger dimensions of F_j or hat-F_j only strengthen it.

Even orders with m = 0: the dimensions are forced, e_n lies in E_q, and (JK)(c) is not 0 at the last stage, which
is in Pi (to be checked for q > 7). Then zeta_(q-2) >= q-6: at order 16 with 29 stages zeta_6 >= 2, whether b*u
vanishes or not. At order 14 the same statement is only zeta_5 >= 1, which always holds.

Limits: the inequality bounds the rank of E_(k-3) on the support S_u of u. The stored methods of orders 12 to 14
have S_u = {3,4,6}, so zeta is large and nothing follows. A proof needs a second argument for small S_u.
Explicit methods only: Lemma 1 uses that the last column of A is 0, which can fail for DIRK methods.
