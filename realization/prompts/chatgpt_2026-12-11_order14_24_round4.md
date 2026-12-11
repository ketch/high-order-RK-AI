Continue `cgpt/order14-24/` (same folder, same standards and labels [P], [X], [M], [N], [Q], [H] as before). Thank you for round 3: the eleven-generator unit certificate and the first-pivot finiteness proof for ordinary II-beta / II-beta are what we needed. Since then our side has added a method for A2 (below). It reduces the two remaining A2 assignments to a local question at the fibres w = 0 and w = 1. Please take that local question first.

Our notes on the new A2 method are in `realization/one_more/order14_24_finish/NOTES.md` (called "the finish notes" below). If that file is not in your copy of the repository, everything you need from it is restated here. Its `src/` folder is only an unmodified copy of your folder and contains nothing new.

## Status as of 2026-12-11

| Case | Status | Source |
|---|---|---|
| A–B | [P, X] Excluded. | your README.md, status table and Sections 2–4 |
| Branch 1 (A1, one endpoint) | [X] The reconstructed b-eliminant e(b) of degree 97 splits over Q into irreducible factors of degrees 1, 1, 3, 10, 12, 22, 48. This gives seven Galois orbits of (b, k). Each orbit is excluded over Q: the non-endpoint end fails all eight opening tests at a degree-one place. [X] That no other b occurs (completeness of the list) is now exact: e(b)^2 m^6 lies in the ideal I' over Q (m = c Y (Y - c) lc_Y(D)), checked twice by independent exact routes. It still rests on README Secs. 6-10 (including your 43 finite-shape orbit exclusions, which give lc_Y(D) != 0) and on Singular's Groebner basis over Q. No action needed from you here. | `realization/one_more/order14_24_branches/NOTES.md`, "Branch 1: exact chain completed (2026-12-11)" and "Checks (2026-12-11)" |
| Branch 2 (A1, neither endpoint) | [P, X] Excluded. | your README.md, status table and Section 10.2 |
| A2, common quartic / common quartic | [P, X] Excluded by your certificate. We have not rechecked it. | `quartic-certificate.md`; finish notes, "Status" |
| A2, mixed (common quartic left, regular right) | [M] Our same-point norms have gcd exactly w^240 modulo two primes. Open: ord_{w=0} >= 240 in characteristic 0. | finish notes, "A2: results" |
| A2, regular / regular | [M] Our same-point norms have gcd exactly w^833 (w-1)^833 modulo two primes. Open: ord >= 833 at w = 0 and at w = 1 in characteristic 0. | finish notes, "A2: results" |
| B–B, all seven pairs | [P, X] Finitely many candidates in each pair (your result). Exclusion of the candidates not done, on either side. | your README.md, status table and Section 10, item 4; `bb/README.md`, first table; finish notes, "B–B" |

The seven open B–B pairs are I-alpha/II-beta; I-beta/I-beta, I-beta/II-alpha, I-beta/II-beta; II-alpha/II-alpha, II-alpha/II-beta; II-beta/II-beta (your README.md, Section 10, item 4). Our own direct msolve attempts on the seven B–B systems did not finish within the limits used, up to 25.7 GB; all those jobs were stopped (branch notes, "Summary" and "Peak memory").

## The same-point norm method for A2 (finish notes, "A2: method")

**Notation.** It follows your round3.md ("Two systems in the single unknown w") and `quartic-certificate.md`.

- f and g are the left and right central quintic shapes. w is the central (middle) node.
- The residual central curve has degrees (125, 125, 40) in (f, g, w) (your `interior/last_pair/README.md`, section A2). Over each node w there are 40 moving points. The other 30 of the 70 central points, counted with multiplicity, lie on the ten constant sections.
- h = (1, 3, -4, 7, 13) is the fixed linear form of `quartic-certificate.md`, applied to the coefficient vector of a quintic. M(w, h) is your 70 x 70 coefficient matrix for the hyperplane h(g) = 0.
  - H_g(w) = det M(w, h) / (w^30 (w-1)^20) and H_f(w) = H_g(1-w).
  - Up to nonzero scalars, H_g and H_f are the norms of h(g) and h(f) over the 40 moving points (`quartic-certificate.md`, "The norm polynomial").
- Q is your common-quartic 4 x 4 determinant at the left end (round3.md, "A four-by-four quartic test"). It has degrees 2 in f, 4 in g and 4 in w.
- I is your reduced degree-69 prefix invariant, I(S) = Res(F, B) / (Res(D, E)^3 J_4^15), with F, B, D, E, J_4 as in `interior/end_checks/README.md`, "Removing the rank-three Hankel factor".
  - S_i = B(t^i, (t' - (1-w)) g), as in `a2_rank_circuit.py`, function `test`.
  - I_L = I(S(g, w)) is the left regular cut.
  - I_R = I(S(f, 1-w)) is the right regular cut.
- A common-quartic end requires Q = 0. A regular end requires I = 0, given J_4 != 0 (your quoted results).
- A tilde means evaluation at f/h(f) and g/h(g). So Q~ and I_R~ are rational functions on the residual curve.
- For a section sigma of O(a, b, c) on the residual curve (degrees a, b, c in f, g, w), Norm(sigma)(w) is the product of sigma over the 40 points above w. It is a binary form of degree 125a + 125b + 40c. It vanishes at w0 exactly when some point above w0, counted with branches, has sigma = 0 [P].

**The polynomials.** All are defined up to nonzero global scalars.

| Name | Definition | Degree bound |
|---|---|---:|
| NQ | H_f^2 H_g^4 Norm(Q~) | 910 |
| NIL | H_g^69 Norm(I_L~) | 11,385 |
| NIR | H_f^69 Norm(I_R~) | 11,385 |
| Psi_z^mix | H_f^69 H_g^4 Norm(Q~ + z I_R~), the norm of Q h(f)^67 + z I_R h(g)^4 | 11,885 |
| Psi_z^reg | H_f^69 H_g^69 Norm(I_L~ + z I_R~) | 20,010 |

Here z is a scalar parameter. For Psi_z^reg the corresponding section is I_L h(f)^69 + z I_R h(g)^69. The finish notes do not write this section out; it is our reading of the definition.

**Why same-point norms suffice [P].** Suppose a physical bad pair exists at w0. Then w0 != 0, 1, and some point above w0 has both cuts zero. Hence Psi_z(w0) = 0 for every z. So w0 is a common root of Psi_1 and Psi_2 in characteristic 0. No guard and no chart is needed, because Psi_z is the norm of a section. This differs from your two-cut rank test with C and C^+ in round3.md.

**Evaluation at a node.** At each node w0 in F_p we use your `fibre()` from `interior/last_pair/a2_norm.c`.

- `fibre()` returns the 40-dimensional cyclic algebra F_p[s]/m(s) of the moving points. Here m is the monic degree-40 relation for Y = y(f)/h(f), y = (5, -2, 9, 4, -7). The algebra comes with the residues of f/h(f) and g/h(g).
- The ten constant sections are removed with the annihilator prod_j (Y - lambda_j)^{e_j}. Here lambda_j is the value of Y on the j-th constant section, and e_j = 1, 1, 2, 2, 3, 3, 4, 4, 5, 5.
- **Added check: m(lambda_j) != 0 for all ten j.** Together with Krylov rank 40, it forces the constant-section parts to have exactly their generic dimensions 1, 1, 2, ..., 5, 5. This holds both mod p and over Q at the integer node. Hence the residue algebra is exactly the moving part, and the value mod p is the reduction of the rational value [P].
- The cuts are computed in the residue ring. I_R = Res(F, B) times the inverse of Res(D, E)^3 J_4^15. The inverse requires a nonzero norm. Norms are resultants with m.

**Checks of our circuit** (finish notes, "Checks of the circuit").

- [M] Our evaluation of the prefix parts agrees with your `prefix_invariant.evaluate_at` (ratio 1) at three random integer moment vectors modulo 1000003.
- [M] At both primes every polynomial in the table attains its degree bound exactly. Extra nodes beyond the bound (704 to 11,179) all agree.
- We used the primes 1000003 and 998244353, and the node ranges w = 2..12091 and w = 2..20801. The scripts, in `realization/one_more/order14_24_finish/`, are `a2_nodes.py` (NQ, NIL, NIR) and `a2_nodes2.py` (Psi), with `a2_interp.py` and `a2_interp2.py` for interpolation. No node was skipped. No node failed the m(lambda_j) check.

**Results** (finish notes, "A2: results"). The factorization patterns are identical at p = 1000003 and p = 998244353. In the table, B(w) = 66w^4 - 132w^3 + 84w^2 - 18w + 1 is the quartic of `quartic-certificate.md`, not the pairing.

| Quantity | Result mod p |
|---|---|
| deg NQ, NIL, NIR | 910, 11,385, 11,385 (the bounds) |
| ord_{w=0} of NQ, NIL, NIR | 244, 1756, 1032 |
| NIR vs NIL | NIR(w) = c NIL(1-w) |
| gcd(NQ, NIR) | w^244 (2w-1)^10 B(w)^2 |
| gcd(NIL, NIR) | w^1032 (w-1)^1032 (2w-1)^70 B(w)^34 |
| gcd(NQ, NIL) | NQ (NQ divides NIL) |
| gcd(Psi_1^mix, Psi_2^mix), also with Psi_3^mix | **w^240** |
| gcd(Psi_1^reg, Psi_2^reg), also with Psi_3^reg | **w^833 (w-1)^833** |

The 244 degrees at residue w = 0 that you found at 65,537 (`quartic-certificate.md`, last section) also occur at both new primes. The common zeros at w = 1/2 and B(w) = 0 of the separate norms disappear in the same-point norms, since I_R != 0 at those zeros of Q.

**Positive control** (finish notes, "Positive control"). At p = 1000003, the same-end norm Norm(Q_L + z I_L) has degree 11,635, and its gcd over z = 1, 2, 3 is exactly NQ (degree 910). This used 12,408 nodes and 522 extra checks, with 0 mismatches. So the same-point test returns genuine common zeros when they exist.

**What this proves, and the gap** (finish notes, "Consequence").

- Let G be the rational gcd of Psi_1^mix and Psi_2^mix. Both have full degree 11,885 mod p, so deg G <= 240.
- Every root of G reduces to 0 at every place over either prime.
- Hence, **if ord_{w=0} Psi_z^mix >= 240 in characteristic 0 for z = 1, 2**, then G = c w^240, and the mixed assignment is excluded, since a physical bad node w0 is never 0.
- Regular/regular works the same way. There we need ord >= 833 at both w = 0 and w = 1 for z = 1, 2, and then G = c w^833 (w-1)^833.
- These lower bounds are not proved. Mod-p orders bound the characteristic-0 orders only from above. Without a height bound, more primes cannot close the gap.

**What we know at w = 0 [N]** (finish notes, "What is at w=0").

- `a2_w0_numeric.py` computed the 70 points at w = 10^-3, 10^-5 and 10^-7 (mpmath, 120 digits).
- The moving points converge to the monomial constant sections. On several branches f is approximately (w^4, w^3, w^2, w, 1) in the t^1..t^5 coefficients, tending to t^5.
- So the w = 0 fibre is a collision of the 40 moving branches with the ten constant sections. H_g has its w^30 there.
- The numerical values of I_L and I_R underflow at this precision. We therefore do not quote numerical orders.

**Gaps we found in your argument** (finish notes, "Errors or gaps found").

1. In `interior/last_pair/a2_norm.c`, `fibre()` does not check m(lambda_j) != 0. At a node where a moving point meets a constant section mod p, the computed value could then be wrong. This affects the justification of your 65,537 norm calculations as well as ours. No node failed the check in our runs.
2. We found no mathematical error in the parts we used. We did not re-verify the following quoted facts: the degrees (125, 125, 40), the Chow-form normalization of H_g, and the irreducibility and divisibility of I.

## Requests, in order of priority

1. **A2: the local analysis at w = 0 and w = 1.**
   - Prove in characteristic 0 that ord_{w=0} Psi_z^mix >= 240 for z = 1, 2. Better, prove that w^240 divides Psi_z^mix as a polynomial in (w, z).
   - Then prove ord >= 833 for Psi_z^reg at w = 0 and at w = 1.
   - Together with the modular gcds above, this would exclude both remaining A2 assignments exactly.
   - A Puiseux or valuation analysis of the residual branches through the constant sections at w = 0 seems the natural route. It is the kind of calculation you did in `a2_constant_contact.py` and `a2_quartic_contact.py` at other nodes. Account for every branch above w = 0, with ramification, and for the orders of the normalizing factors H_f and H_g there.
   - One way to organize this [H] follows from the definitions. Write ord_0 for the order of vanishing at w = 0, and v_P for the valuation at a place P of the residual curve, normalized so that v_P(w) is the ramification index of P. Then ord_0 Psi_z^mix = 69 ord_0 H_f + 4 ord_0 H_g + (sum over places P above w = 0 of v_P(Q~ + z I_R~)), and similarly for Psi_z^reg. Use it only if you agree.
   - NIR(w) = c NIL(1-w) suggests that reflection relates the orders of Psi^reg at w = 1 to those at w = 0, possibly with z replaced by 1/z. Prove or disprove this before you rely on it.
   - Any other exact argument is equally welcome. For example: an explicit bound on the coefficient heights of Psi_z, combined with enough primes at which the low coefficients vanish.
   - If the lower bounds turn out to be false (a characteristic-0 order below 240 or 833), say so. Then give the remaining characteristic-0 roots, with their residue reduction, and test them against the original equations.
   - Please also reproduce at least one of our modular gcds (one prime, one assignment) with your own code, including the m(lambda_j) check. Then the [M] input to your proof does not depend on our code alone. If this exceeds the resource limits below, say what it would need instead of running it.
2. **Fix the m(lambda_j) gap.** Add the check m(lambda_j) != 0 to `fibre()`. Rerun the 65,537 norm calculations of `quartic-certificate.md` with it, and report whether any node fails. If you think the check is unnecessary, explain why.
3. **B–B: exclude the finitely many candidates in all seven pairs**, with exact certificates.
   - What is known so far:
     - The I-alpha source curve C(D, T) has bidegree (36, 18). Every surviving node pair has the unique scale c = U/V, of bidegree (24, 12) after content removal. Both node projections are unramified there (round3.md).
     - The I-beta and II-alpha source curves have bidegree (90, 54) (round3.md, "The six finite B–B pairs").
     - In ordinary II-beta / II-beta, the residual degree-612 component is cut properly by the reflected trace (`bb/first-pivot-proof.md`).
     - Your direct attempts at the reflected-plane minors stopped at the resource cutoff (round3.md, last paragraph of "Both node projections on the I-alpha source").
   - Our finish agent suggested the following route, which needs no factorization over Q (finish notes, "B–B"). It is a suggestion, not a result.
     1. Compute the candidate polynomial in D mod p by the same norm method.
     2. Show that it is squarefree mod p with its full degree.
     3. Test the opposite conditions at each residue root in F_{p^k}: the two eigenline assignments, the recovered g, its normalized moments in the opposite opening family, and its own scalar rows.
     4. Lift with your unit-at-a-simple-place argument.
   - Use this route or a better one. For each pair, state whether it is excluded, and which candidates (if any) survive which tests.
   - If a pair cannot be finished within the limits, give the exact remaining finite system and its size.

## Outputs

- Scripts with fixed seeds and stated primes. Exact certificates that we can check independently (cofactors or row-space identities over Z, local expansions with every coefficient checked, explicit valuation tables). A deletion or positive control for each exclusion, as in round 3.
- Keep `run_all.sh` reproducible and single-threaded, with each case under 1 GB and a few minutes. If something needs more, stop and say what it needs.
- msolve as before: the build from current source (`HEAD-f5216f9`), with coefficients reduced modulo the prime in every prime-field input.
- Update the headline and the status table at the top of README.md. Write the new material in a `round4.md` with a log, as for round 3. For each A2 assignment and each B–B pair, say whether it is excluded over characteristic 0 or only modulo primes, and label every statement.
