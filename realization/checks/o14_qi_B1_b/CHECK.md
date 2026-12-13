# Check B of task B1: the II-beta/II-beta source lies on the degree-612 curve (inventory items Q7-Q9)

Checker B (independent recomputation), 2026-12-13. Scope: `realization/checks/o14_quoted_inputs/INVENTORY.md`,
Section 2 items Q7-Q9 and Section 3 task B1: every admissible II-beta/II-beta source point lies on the moving
degree-612 curve S used by rounds 6-10 of `cgpt/order14-24/`. I did not look at `realization/checks/o14_qi_B1_a/`
and did not run or import ChatGPT's code (read only). Own code: SymPy, Julia/Nemo 0.57 (FLINT), Singular 4.4.1.
Notation, method, all numbers and reproduction: `NOTES.md`.

Labels: [P] argument re-derived here, [X] exact computation (over Q or a number field, or an exact place argument with
its lifting conditions checked), [M] modulo a prime only, [Q] quoted (location given).

## Verdicts

| Item | Statement (as used) | Verdict |
|---|---|---|
| Setup | II-beta source equations from README Secs. 3, 9, bb/README.md | **Re-derived [X]**: rows 1..6 equal c^{-j} m_j of the polynomial local identity (SymPy); opening moments, content k(k-1), exceptional list, pure-direction factor e = -X^2 delta/120. Degree table of round3.md reproduced (13, 18, 29; 3, 3, 6; 6, 7). Positive controls: every recovered point on S satisfies the polynomial identity; own tau equals the team's earlier tau at source points. |
| Q8 | H = k^82 X^82 delta^50 L11^7 L22^7 L25^19 L3^3 G_612, G_612 irreducible, multiplicity one | **Confirmed [P, X]**. Exact over Q on ChatGPT's line k = 2X+3 and on an own line k = -3X+5 (1,720 exact nodes each, quotient interpolated and checked, irreducibility by degree patterns at 5 and 8 primes, quotient coprime to all forced factors). Lower bounds: every hand step of first-pivot-proof.md re-derived and every polynomial fact it uses checked exactly. |
| Q8 | Unit trace at (1009, 7, 463) | **Confirmed [X]**: node 463, scale 259, tau a unit; also at 5 further own places on G_612. |
| Q9 | Every physical point of a rank-three pivot chart lies on a curve birational to G_612; generic node and scale gcds of degree <= 1 | **Confirmed [P, X]** with an own cover argument (Krull dimension on each pivot chart, the H factorization, the forced-divisor order argument, the later-pivot curves, generic gcds linear at places on G_612). See NOTES Section 3. |
| Q7 | E nonzero at every admissible ordinary shape | **Confirmed [X]** (Singular): common zeros of its coefficients are two shapes with opening rank < 3. |
| Q7 | Rank <= 1 impossible | **Confirmed [P, X]**: hand argument re-derived; final equations have no admissible zero (Singular, ideal = 1). |
| Q7 | Rank two excluded on the ordinary chart | **Confirmed [X]**: the rank <= 2 locus (Singular, exact primes) is the same two shapes as ChatGPT's, both with vanishing opening row. |
| Q7 | Zero normalized node excluded (bases 21, 52) | D = 0: **confirmed [X]** (one admissible prime of degree 21; tau != 0 at every scale root at 5 places; ChatGPT's place lies on it). T = 0: **confirmed [X]** (zero-dimensional set of length 66; one admissible part of degree 52; tau != 0 at every scale root at 11 places, the first being ChatGPT's (1009, 645, 390) with the same scale factor degrees 1, 1, 4). |
| Q7 | Six exceptional pencils excluded | k = 5/6: **confirmed [X]** (degree-54 orbit, tau != 0 at 3 places; all other charts empty). k = 3/2: **confirmed [X]** (degree-126 orbit, tau != 0 at 8 places; five small orbits and all other charts empty after guard saturation). Quadratic k: **confirmed [X]** (norm factors (264,1), (2,3), (6,7), (12,7), (14,19), exactly ChatGPT's list; the 264-orbit fails tau at 12 places; the four small orbits carry no first-pivot candidate (Singular for degrees 2, 6; exact number-field gcds for 6, 12, 14); later pivots, rank <= 2, zero nodes, E vanishing: empty). Positive controls: the same Singular pipeline returns a nonempty length-54 set over the k = 5/6 orbit; N(J^2 q) = 0 for all pencil moments. |
| Q7 | Later pivots finite | **Confirmed [X]**: two (18,14) curves; on one all four pivots vanish at the node, on the other the scale gcd is 1 at (1009, 6, 52) (node 889, as ChatGPT) and a second place. |
| Q7 | Coincidences D, T in {1, k}; opening lines X = k, 1, 1/2, k = 1/2 finite | **Not recomputed; shown unnecessary [P]**: in the cover argument a curve inside these loci would be a component of H = 0, and S is not contained in any of them (witness values). Finitely many points of S on them are part of the round 6-10 count. |

## Problems found

1. (Minor, wording) round3.md: "common coefficient content in k,X is k^8 (k-1)^3 X^5" refers to cofactors built from
   the raw moments; with the primitive moments the content is k^5 X^5. No effect.
2. (Minor, wording) The k = 3/2 first-pivot projection list of bb/README.md (degrees 126, 1, 6, 1 with
   multiplicities 1, 3, 12, 18) is normalization dependent; my unreduced eliminant has 126, 1, 1, 2, 4, 6 with
   multiplicities 1, 3, 46, 7, 7, 19. All small factors are empty of admissible points, so the conclusion stands.
3. (Minor, completeness) The pure-direction exclusion in bb/README.md is stated for DT != 0; the zero-node and X = 0
   cases need one more line each (NOTES Section 3, item 2; both hold).
4. (Stale text) first-pivot-proof.md line 3, round3.md line 3, bb/README.md "The first-pivot test" last sentences,
   round4.md "Global sizes" (no emptiness certificate; "Finite, open"): superseded by rounds 5-10.

No error affecting the conclusion was found.

## Recommendation

With check A this brings Q7-Q9 to "checked twice" if check A agrees. Commit this folder (`CHECK.md`, `NOTES.md`,
`code/`, `logs/`, `data/`; about 5 MB, `data/` holds the residual polynomials on the two lines and the exceptional
eliminants). Suggested FINDINGS wording: "Q7-Q9 (II-beta/II-beta source on the degree-612 curve S) re-derived and
recomputed independently (check B, own SymPy/Nemo/Singular code): H factorization exact on two lines with hand lower
bounds re-derived; cover argument; all exceptional sets (rank <= 2, zero nodes 21/52, six pencils, later pivots)
excluded exactly or at places; coincidence loci and opening lines not needed." 
