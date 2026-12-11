# Check A of `../../game_search2/NOTES.md` (warm-started one-end game; exact lifts at k = 8, 9, 10)

Date: 2026-12-11. One AI checker (checker A). Labels: [X] exact computation over Q or a number field; [M] exact
computation modulo a prime; [P] short argument given here; [Q] quoted. Scope, as assigned: the exact parts of
Sections 3 and 4 (claims 1, 2), and two of the [M] values of Section 3 (claim 3). Sections 1, 2 and 5 were not
checked.

## Verdict: **holds with corrections** (the corrections are minor and change no number)

| claim | result |
|---|---|
| 1. N(8) <= 20, N(9) <= 24 over K = Q(T) of degree 10 with 6 real embeddings; N(10) <= 28 over L = K(s), s^2 = D, D > 0 at all real embeddings of K | **holds** [X], own verifier |
| 2. op20.json is the exact 15-stage opening of E20 (orders 1,2,3,4,4,5,5,6,6,7,7,8,8,9 after the start stage; u_7, u_8, u_9 = 2, 5, 8); the transfer modulo P is legitimate | **holds** [X] (opening), [M] (transfer) |
| 3. [M] values N(11) <= 33 and N(12) <= 38 | **hold** [M] modulo P; the plays were also replayed and verified modulo two further primes each [M] |

Corrections (Section 5): (a) the note does not show that the quadratic extension at k = 10 is a field (lift.py assumes
it); it is, but the natural norm test is inconclusive there; (b) file locations and the format of the stored lift files.

## 1. Definitions used (re-derived, `../../growth_measure/NOTES.md`, Section 1)

A system (A, C = diag(c), eta) on n stages, A strictly lower triangular. For a word w in two letters, x_w = w(A, C) eta
and p_w = w(J, t) 1 (J = integration from 0, t = multiplication by t; the letter A corresponds to J and C to t), so
p_w has degree |w|. E_k = span{x_w : |w| <= k}. The system is *admissible at k* if every linear relation among the x_w
(|w| <= k) also holds among the p_w, that is, the combined vectors (x_w, p_w) span a space S_k of the same dimension as
E_k. For a partial system I use U_j = {q in P_j : (0, q) in S_j} and u_j = dim S_j - dim E_j. [P] This equals the
annihilator of M_j (the functionals of the rows of order j) used in the notes: (r, nu) is a row of order j exactly if
(r, -nu) is orthogonal to S_j, so the annihilator of the projection of S_j-perp to the nu-coordinates is
{q : (0, q) in S_j}. The order h_m of stage m is the largest j at which R_j(m) is larger than R_j(m-1), the rows of
order j supported on stages <= m; I compute it as the largest j at which the coordinate of stage m is not a pivot
column of S_j, with the polynomial coordinates ordered first. (dim R_j(m) = m + j + 1 - rank of S_j restricted to these
coordinates.)

## 2. Claim 1: the lifts (k = 8, 9, 10) [X]

**Regeneration.** I ran the repository copies of `lift.py`, `qe.py` (game_search2) and `nf.py`, `env_q.py`
(game_search) with the arguments of the notes (seed 1, 20 tries) on `res/w8.json`, `res/w9.json`,
`res/w10_s3_B20.json` (the repository copies are byte-identical to those on the workstation) and on `op20.json`
(md5 91e35aa7..., the same file as `../orders20_23_exact/tmp/op20.json`). The three outputs have the same content as
the author's stored lift files (A, c, eta, field, orders equal); the stored k = 8, 9 files only lack the key
`extension_D`, which a later version of lift.py writes. Run times 6 s, 23 s, 191 s.

**Own verifier** (`fields.py`, `verify_sys.py`, `chk_lift.py`; nothing of the author's checker is used). Exact arithmetic
in K = Q[x]/(g) (fmpq_poly modulo g) and in L = K[s]/(s^2 - D) (pairs). The verification:
1. A strictly lower triangular and A eta = C eta, exactly.
2. Closure level by level. A ring map to F_p (p about 2^61, x -> a root of g modulo p, s -> a square root of D(root);
   all denominators prime to p) decides which candidate words are new: a word whose x-part is independent modulo p of
   the earlier ones is independent over the field (a nonzero minor modulo p is nonzero), so dim E_k >= number of such
   words. For all three systems this number is n.
3. Every other candidate of level j is shown **exactly** to lie in V_j, the span of the combined vectors of the chosen
   words of level <= j: alpha = B^-1 x is computed over the field, its support is on words of level <= j, and the
   polynomial part equals the same combination; B alpha = x is re-multiplied as a control.
4. [P] By induction on j, every (x_w, p_w) with |w| <= j lies in V_j: the images under (A, J) and (C, t) of the chosen
   words of level <= j-1 are exactly the candidates of levels <= j. So S_k = V_k has dimension n = dim E_k: the system
   is admissible at k with dim E_k = n.

| k | stages | field | strictly lower tri., A eta = C eta | dim E_k | admissible at k | time |
|---|---|---|---|---|---|---|
| 8 | 20 | K | yes, yes | 20 | yes | 0.4 s |
| 9 | 24 | K | yes, yes | 24 | yes | 1.3 s |
| 10 | 28 | L = K(s) | yes, yes | 28 | yes | 15 s |

All three were also verified at a second prime ideal (control 0 in `ctrl*.log`), and the author's stored files
(`res2/lift8.json`, `lift9.json`, `lift10_s3.json` on the workstation) pass the same check (`chk*_orig.log`).

**The fields.**
- g is irreducible over Q of degree 10 (flint factorization), and has exactly 6 real roots (sympy's exact root count;
  isolating intervals (-3,-2), (-2,-1), (-1,0), (0,1), (1,2), (2,3)). So K has 6 real embeddings.
  k_in_T satisfies the quintic in K.
- L at k = 10. D lies in Q(T^2) = Q(k) (only even powers of x). [P] If sqrt(D) = a + bT with a, b in Q(k), then
  ab = 0, so sqrt(D) is in K only if D or D T^2 is a square in Q(k). For both, the minimal polynomial m over Q has degree
  5 and m(y^2) is irreducible of degree 10, so neither is a square: **D is not a square in K and L is a field of degree
  20** [X] (`dsq.py`). (The norm of D from K to Q is a square, because D lies in a subfield, so the norm test alone
  does not decide this.)
- Sign of D at the 6 real roots of g: exact rational interval arithmetic on isolating intervals refined to width 2^-80
  gives D = 1.7506, 0.6101, 0.2395, 0.2395, 0.6101, 1.7506 (roots -2.694, -1.523, -0.895, 0.895, 1.523, 2.694), all
  > 0 [X]. The author's values (1.75, 0.61, 0.24) agree.
- [P] (as in the notes) A field embedding into R is injective, so the identities and the independence statements above
  hold for the real images; the nodes lie in the field. Each of the 6 real embeddings of K (12 of L) gives a real
  system with the same counts. **So N(8) <= 20, N(9) <= 24, N(10) <= 28 for real systems [X].**

**Negative controls** (`ctrl.py`): at level k+1 the same verifier reports "not admissible" for all three systems
(dim E_(k+1) = n, the polynomial parts do not follow); perturbing row n of A by 1/7 at column 1 and compensating at
column 2 (so that A eta = C eta still holds) also gives "not admissible" for all three, and the same perturbation of
row n/2 for k = 8, 9. (For k = 10 the row-n/2 control was stopped after 15 minutes of exact arithmetic with large
coefficients; it gave no result.)

Equal-node pairs in the lifted systems include the four of the opening ((4,5), (6,7), (12,14), (13,15)) and the
repeated nodes of the later moves, e.g. (17,2), (18,16), (19,16) at k = 8.

## 3. Claim 2: the opening and its transfer (`chk_opening.py`)

Exact, over Q(k)(T) with quintic(k) = 0 (irreducible) and T^2 = disc(k) (its norm is not a square in Q, so disc(k) is
not a square in Q(k)), with my own closure and pivot computation, cap 10 [X]:
- 15 stages, strictly lower triangular, A z = C z, c_1 = 0, equal-node pairs (4,5), (6,7), (12,14), (13,15);
- orders h_m = 10 (start stage, capped), **1, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9**; the levels at which each stage
  adds a row form an initial segment, as Lemma A(i) requires;
- dim E_j, j = 0..10: 1, 2, 4, 6, 8, 11, 14, 15, 15, 15, 15; u_j: 0 for j <= 6, then **u_7, u_8, u_9 = 2, 5, 8**, u_10 = 10.

This is the opening of E20 (Section 3 of `../../moderate/explicit20to22/NOTES.md`: orders 7, 8, 8, 8 after opening 5
with "u_9 is in fact 8"), and it agrees with `../orders20_23_exact/logs/exact_opening20.log` (kernel dimensions 2, 5, 8).

Transfer modulo P [M]: P = 2147483579 is prime; quintic(516618248) = 0 and disc(516618248) = 1541377708^2 modulo P; every
denominator of op20.json is prime to P. So reduction is a ring map from the subring of p-integral elements, and every
exact identity survives. The orders, dim E_j and u_j computed modulo P are identical to the exact ones, so no rank
drops modulo P. The reduced nodes equal the first 15 nodes stored in `wm11_B60.json` and `wm12_B60.json`.

## 4. Claim 3: k = 11 (33 stages) and k = 12 (38 stages) [M]

`chk_mod.py` (own closure modulo P, from the stored (A, nodes, eta) only):

| file | k | stages | dim E_k | admissible | A eta = C eta | d-sequence equal to stored |
|---|---|---|---|---|---|---|
| wm11_B60.json | 11 | 33 | 33 | yes | yes | yes (0,0,1,2,3,5,7,9,11,14,18,21) |
| wm12_B60.json | 12 | 38 | 38 | yes | yes | yes (0,0,1,2,3,5,7,9,11,14,18,21,25) |
| wm11.json (B = 20) | 11 | 34 | 34 | yes | yes | yes |
| wm12.json (B = 20) | 12 | 39 | 39 | yes | yes | yes |

The first 15 nodes equal the reduced opening; the 15x15 block of A does not, because `to_state` rebuilds the stage
rows from the functionals (another basis of the same stages); this is not an error.

**Other primes.** I replayed the two stored move logs modulo other primes q with the property of P (a root of the
quintic, disc a square), using copies of the author's env.py, linalg.py and transfer.py with the prime replaced
(fresh and layer nodes random, repeated nodes the same stage, special nodes recomputed modulo q), and checked the result
with my own modular verifier. Of 9 primes tried, the k = 11 play replays to **33 stages, admissible at 11, modulo
2147482327 and 2147482621**, and the k = 12 play to **38 stages, admissible at 12, modulo 2147482693 and 2147482697**,
with the same d-sequences [M]. At the other primes a special move fails: its rank-drop locus has no root in F_q, as
expected for loci of degree > 1 (the notes report a cubic locus at k = 11, `logs/lift11.log`). This makes an accident
modulo P unlikely, but these values are still [M]: a lift to characteristic 0 with real nodes is not available
(Section 4 of the notes, "Not lifted").

## 5. Corrections and remarks

1. **The extension field (Section 4).** The note says the locus is "an irreducible quadratic y^2 + a y + b over K";
   lift.py does not test this (special_nodes_nf only returns roots of degree-1 loci, and qe.py inverts u^2 - v^2 D
   without checking that L is a field). It is true (Section 2 above): D is not a square in K. A sentence to this
   effect, with the argument through Q(k), should be added; the norm N_{K/Q}(D) is a square, so it is not the test to
   cite.
2. **Files.** On the workstation the lift files and the w*.json results are in `res2/`, not `res/` (Section 6 says
   `res/lift*.json`). The stored `lift8.json` and `lift9.json` lack the key `extension_D` (older lift.py); regenerated
   files have the same data.
3. Not an error: the lifts are "seeded" and reproduce exactly (same A, c, eta).

## 6. Files

In this folder: `fields.py` (exact arithmetic, parser), `verify_sys.py` (exact and modular verifiers), `chk_lift.py`,
`dsq.py`, `ctrl.py` (claim 1), `chk_opening.py` (claim 2), `chk_mod.py`, `replay_p2.py` (claim 3), `run.sh`
(all runs), `logs/` (all logs). Workstation folder `~/rk_chk_gs2_a` (regenerated lift files, 0.9, 2.7 and 17 MB; not
copied). Cores 45 and 46, at most a few minutes each, peak memory below 0.5 GB.
