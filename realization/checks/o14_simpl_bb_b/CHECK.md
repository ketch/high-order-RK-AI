# CHECK (B): "Nine B–B pairs" in `cgpt/order14-24/simplifications/README.md`

Check B, 2026-12-14, own code only (details, notation and reproduction in [NOTES.md](NOTES.md)). No error found.
Every claimed number was reproduced; the bound argument of claim 2 holds as stated.

| # | Claim | Verdict |
|---|---|---|
| 1 | Common form tau U = H(a) C_b, (a, b) = (D, T) for I-alpha, (X, D) or (k, D) otherwise | **Confirmed** [P, X]. Round 5: H(D), U in Q[D, T] with deg_T U = 17 (I-alpha certificate). Round 6: H(a), deg_D U = 53, a = X (I-beta), a = k (II-alpha), per parent Section 3. Layouts confirmed on the identity files (H plus 18 resp. 54 U rows). |
| 2 | deg c <= rv + su from scale equations of bidegrees (r, s), (u, v) on P^1 x P^1 | **Confirmed** [P], own proof in NOTES. Needed: the equations vanish on the moving curve, their primitive parts have nonzero Res_c (then a generic scale fibre is automatically isolated), and the plane map is birational (generic uniqueness of the scale). No counterexample under these hypotheses. Controls [M]: I-alpha 18 points of C over a generic c0 out of 34 intersections; I-beta and II-alpha 72 moving roots, degree 219 <= 225. |
| 3 | Bidegrees (4,3), (6,4); (13,6), (18,9); moments (2,2) after D^2 T^2, (8,3); T pair (5,2); (d_a, d_b) = (18,36), (54,90); deg c <= 34, 225; d_f <= 278, 1827; d_cT <= 70, 675 | **Confirmed** [X] for the bidegrees, derived from the definitions (moment forms and scalar rows rederived; scale equations own); positive controls at the recorded places [M]. (d_a, d_b) [M] from own equations (the I-beta/II-alpha counts 56 and 94 include a (4,2) curve at c = infinity; the source curve gives 54 and 90), exact in FINDINGS 213, 236 [Q]. The derived degree bounds follow [P, X]. |
| 4 | Round-nine lemma applies uniformly: deg tau <= 3(6 d_f + d_cT); residual bound with deg_b U <= d_a - 1; inputs deg_a U / deg H = 477/439, 2501/2409, 2433/2341 | **Confirmed** [P given Q]. The scalar rows, U, M, V, G, B of round nine are exactly our source-independent moment rows; the congruences of the pole-of-w step are identities [X]; h != 0 at a place of each source [M]. The remaining step is the round-6 adjugate estimate (FINDINGS 229, 242). Residual formula re-derived [P]. Inputs read from the reconstructed identity files [X] (SHA-256 as recorded): 439/477 (deg_T U = 17), 2409/2501 and 2341/2433 (deg_D U = 53). |
| 5 | Trace bounds 5214, 34911, 34911; residual 14412, 174735, 171063; zeros 21528, 209304, 205524 from 1196, 3876, 3806 fibres; each pair excluded | **Confirmed** [X] arithmetic; fibre counts 3,876 and 3,806 recounted from the verifier outputs (contiguous, no overlap, zeros = 54 x fibres in every file) [X]; 1,196 [Q] (run log; FINDINGS 213 check A: 1,336 with own verifier). Zeros exceed the residual bounds in all three sources, so the identities hold [P, X given Q]; with the header exclusions (FINDINGS 213, 229, 230) the nine pairs are excluded [P, X, Q]. Control: deg tau = 466 for I-alpha modulo 2^31 - 1 [M], below 5,214. |
| 6 | Which earlier inputs remain; degree 72 and earlier global trace bounds unnecessary | **Confirmed**, see the table below. |

## Claim 6: inputs of the uniform argument

| Input | Used for | Checked twice? |
|---|---|---|
| Exact identity on accepted fibres (verifier and runs) | zeros count | Yes: FINDINGS 213 (I-alpha, own verifier in check A), 229 and 236 (verifier read line by line; independent verifier on 58/59 fibres); counts recounted here |
| C irreducible over Q, bidegrees (36,18), (90,54) | d_a, d_b; zero count per fibre | Yes: FINDINGS 213, 236, 242; [M] confirmation here |
| Generic uniqueness of scale (I-alpha global scale formula, round 3; I-beta/II-alpha corank argument, round 6) | birational plane map in claim 2 | Yes: FINDINGS 242 (Q14, Q17) |
| Scale-equation bidegrees, moment and T bidegrees | deg c, d_f, d_cT | New; this check (B) and check A |
| Generic rank four and pairing invertibility (h != 0) | sum v(h) = 0 | Yes: FINDINGS 236 |
| Round-6 adjugate estimate, plane membership | p_tau <= 3 v(h_loc) | Yes: FINDINGS 229 (check A), 242 (Q16) |
| Round-9 local rules (pole-of-w transformation) | deg tau bound | Yes for II-beta (FINDINGS 240); source independence shown here [X] |
| C_b != 0 at physical points | specialization of the identity | Yes: FINDINGS 242 (Q14 for C_T, Q17 for C_D) |
| Header factorizations and exclusions (F_422 orbit and small fibres; R_d, F_2335, F_2301; both assignments; three openings for I-alpha) | H(a) = 0 excluded | Yes: FINDINGS 213, 229, 230 |
| Opening equations (parent Section 3), guards, opening classification | moments and tests | Quoted as before (FINDINGS 230 check B rederived the opening relations; 236, 242) |

No longer needed: the exact deg c <= 72 for I-beta/II-alpha (FINDINGS 240) and deg c = 18 for I-alpha (round 4,
quoted in FINDINGS 236); the round-5 pole bound 20,898 and its section-degree membership argument; the round-6
global bounds 23,814 and 12,600 (the adjugate step inside the 23,814 argument is still used). deg a = 54 and
deg D = 90 are still used but follow from the bidegree of C.

## Remarks (no error)

- The round-9 lemma is not essential: the round-6 bound 9(2 d_f + deg w), checked twice for these sources, with
  the new deg c also closes all three counts (residuals 14,832, 178,785, 175,113).
- For I-beta and II-alpha the new trace bound (34,911) is weaker than the proved 23,814; the saving is only that
  the exact degree-72 elimination is no longer needed. Margins: 801, 3,236, 3,168 fibres needed.
- The README's phrase "isolated in the admissible chart" is a consequence of coprimality of the primitive scale
  equations (nonzero Res_c), not an additional hypothesis.
