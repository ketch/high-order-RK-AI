# Check B (independent recomputation): P4 fits no right end, in characteristic 0

Date: 2026-12-13. Checker B. Checked: `../../one_more/order14_gamma_p4/NOTES.md` [G], Sections 0, 1, 3.2, 3.4,
which turns item 16 of `../order14_lower_closed/CHECK.md` ("P4 fits no right end", until now [M] at two primes)
into an exact statement over Q. Own code (PARI/GP through cypari2; sympy for the left end); the author's code was
not read, and two of its scripts were run only at the end for a comparison (item 9). Checker A (who reads the
author's code) was not consulted. Details, method and reproduction: `NOTES.md`.

Labels: [P] argued by hand here; [X] own exact computation over Q or in a number field, no prime; [M] own
computation modulo primes; [Q] quoted, not rechecked here (location given).

## 1. Verdict

**Confirmed [X, given Q]: every one of the 264 candidate planes of P4 (A' 48, B1 72, B2 144) fails testA, testB and
testP, at every point over the algebraic closure of Q.** The computation uses no prime and no dynamic evaluation:
each parameter polynomial is factored over L = Q(y, Y), each factor is proved irreducible over L by its norm, and
the tests are decided by exact linear algebra and resultants in the resulting number fields (degrees 24 to 96).
The numbers of points, the splittings over L (A' 2; B1 1 + 2; B2 2 (double) + 4) and the Galois orbits (48; 24, 48;
48, 96) agree with [G]; the norms of the intrinsic parameters w (A') and nu (B2) are identical to the author's.

What this does not check: the reduction to P4 and Gb, the list of right ends, and the necessity of the three tests
(Lemmas 1, 2 of [N3]) are quoted ([N5] Sections 5, 6; [N3] Section 2; CHECK items 13, 14, 16), as in [G], Section 4.
The candidate planes were rederived as necessary conditions from the facts quoted in [N5], Section 6 (item 3).

## 2. Statements

| no. | statement of [G] | verdict | how |
|---|---|---|---|
| 1 | the P4 conditions give 8y^4 - 48y^3 + 109y^2 - 105y + 35 = 0, 7k = -(8y^3 - 36y^2 + 49y - 21), y != 0 | correct | [X] `left_end.py`: lex Groebner basis of the six equations, saturated by y; [N5]'s form of k agrees modulo the quartic |
| 2 | the 24 pairs (y, Y) form one Galois orbit; L has degree 24 | correct | [X] own primitive element (rnfequation + polredbest), T24 irreducible of degree 24 = 4 * 6 |
| 3 | candidate planes A' (b_11 = 0), B1 (Jb in U), B2 ((t-nu)b in U), with U, U_7 as stated; w* proportional to K/(t-(1-Y)) and in U' | correct | [P] each condition rederived as necessary from the quoted facts (b starts at stage >= 11, Zb = 0, w* in U'); [X] w* computed from B(f, w*) = f(Y) and compared; (K/t)(1-Y) = 0 |
| 4 | A': quadratic in w, e3 != 0; 48 points | correct | [X] K solved in <b, tb, t^2b, Jb, tJb, J^2b> (rank 6); quadratic irreducible over L |
| 5 | B1: gcd of the minors of degree 3, mu = infinity not a solution, splitting 1 + 2; 72 points | correct | [X] own parametrization (different mu); dim(U'+tU'+JU') = 6 at mu = infinity |
| 6 | B2: gcd of degree 8 = g h^2, deg g = 4, deg h = 2; cofactor content constant; nu = infinity not a solution; 144 points | correct | [X] own cofactor normalization B(u2, t) = 0; content constant, so U' is unique for every finite nu [P] |
| 7 | testA, testB, testP fail at all 264 points; no EXAMINE case; control testP(U') fits | correct | [X] in each component field; certificates: rank 4 (testA), Res(quad, D) != 0 with deg quad = 2 (testB), Res(K/t, D) != 0 (testP); `logs/final_*.txt` |
| 8 | Galois orbits A' 48; B1 48 + 24; B2 96 + 48 | correct | [X] each factor over L is irreducible (its norm to Q is irreducible), so its points are one orbit; norm factorizations over Q: 48; 48 * 6^4; 96 * 48^2 (`logs/norms_b.txt`) |
| 9 | (cross-check, author's code run last) | agree | [X] the norms of the author's polynomials in w and nu (from `p4run.py exact none`) are identical to mine; for B1 (basis-dependent mu) the factorization pattern agrees (`logs/cmp_author.txt`) |
| 10 | testB as implemented in [G] returns EXAMINE where Lemma 2 does not apply | consistent | [P] my certificate (five vectors independent at both roots) implies a kernel line with u_s, u_p nonzero and independent, so Lemma 2 (i) applies; the parallel and degenerate branches can never produce it |

## 3. Controls

- testA [X]: 50 of 50 planted planes <Jv, (t-w)v> fit, 50 of 50 random planes fail. Genuine type-A halves over F_q
  [M]: 50 of 53 fit, 3 return EXAMINE (U' inside t^2P), none fails.
- testP [X]: 10 of 10 planted planes <K/(t-Y2), r> fit, 10 of 10 random planes fail; at every P4 component the left
  half's own row w* in U' is found (positive control of the resultant route).
- testB [M]: 886 genuine type-B halves (states Ia, Ib, IIa, IIb; q from 19 to 53; the first checker's `halves.py`,
  unchanged), put at the right end: none rejected. The left data of 3 genuine type-A halves are rejected, so testB
  is not vacuous on data from genuine halves.

## 4. Not checked

- The quoted inputs listed in Section 1 (reduction to P4/Gb, the list of right ends, Lemmas 1, 2 of [N3]).
- The author's code ([G], Section 4 (a)-(c): `p4run.py`, `p4lib.py`, `exring.py`); this is checker A's task.
- Correctness of PARI's `nffactor`, linear algebra and resultants is assumed; the factorization is checked to
  multiply back to G, irreducibility is checked through norms over Q, and the intrinsic norms agree with the
  author's independent code.

## 5. Recommendation

Commit `CHECK.md`, `NOTES.md`, the scripts and `logs/`. Item 16 of `../order14_lower_closed/CHECK.md` can be marked [X, given Q] with a pointer to [G] and to this check.
