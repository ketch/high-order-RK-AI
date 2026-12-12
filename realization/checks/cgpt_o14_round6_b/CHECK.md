# Check B of ChatGPT's round 6 for order 14 with 24 stages (five B-B pairs)

Checker B (independent recomputation), 2026-12-12. Claim (`cgpt/order14-24/bb/round6/README.md`, `degrees.md`,
`checks.log`): if the round-5 inverse identities tau*U = H*C_D hold for the I-beta and II-alpha sources, then
the B-B pairs I-beta/I-beta, I-beta/II-alpha, I-beta/II-beta, II-alpha/II-alpha and II-alpha/II-beta are
impossible in characteristic zero; with the new pole bound, 2,823 (I-beta) and 2,755 (II-alpha) accepted
exact fibres suffice.

Approach: own code only (SymPy, FLINT C programs, Julia/Nemo). No round-6 code of ChatGPT was run or imported.
Inputs used: the round-6 header files `Ib.header.gz`, `IIa.header.gz` (only to compare with the identity files),
the round-5 identity proposals and integer source tables on the workstation, and the outputs of our
verification queue. The trace tau, the source equations, the scale polynomials and the opposite tests reuse our
own round-5 checker code (`realization/checks/o14_round5_b/code/iacore.jl`, `iibtest.jl`, copied here as
`code/core.jl`, `code/iibtest.jl`), extended by `code/src6.jl` for the I-beta / II-alpha sources.

Labels: [P] proved, [X] exact computation, [M] modulo a prime, [Q] quoted. Details and reproduction: `NOTES.md`.

## Verdicts

| Task | Verdict |
|---|---|
| 1. Header factorizations | **Confirmed [X].** H_Ib = 2 (a-1)^2 R_30^2 R_12 F_2335 and H_IIa = 4 (a-1)^4 (6a^2-15a+10)^3 R_9^2 R_12 F_2301 (FLINT `fmpz_poly_factor` of the full H, and exact division by our own candidate factors). F_2335 and F_2301 are irreducible over Q: both by FLINT and by our own degree-pattern test (no proper subset-sum degree survives 30 primes near 2*10^6 and 30 primes near 3*10^6). R_d is the unique irreducible factor of degree d of Res_D(P(0), Q(0)) (our own SymPy computation of P(0), Q(0)), and equals ChatGPT's `.small` factor exactly. |
| 2. Residue-point exclusion at p = 1,000,033 | **Confirmed [M]** with our own reimplementation of the whole chain (source, scale, reflected operator, trace, eigenline assignments, opposite tests). I-beta, a = 717269: the fibre C(a,D) has degree 54 and is squarefree; at every node P keeps degree 6 and gcd(P,Q) is linear; tau has exactly one zero, D = 923649, c = 499181. II-alpha, a = 180004: the same, with D = 48245, c = 388280. At these points both eigenline assignments pass the twelve joint moments; one of them (simple node tr(LS)/tr(S)) also passes the opposite scalar rows; both fail our own I-beta, II-alpha and II-beta opening tests. |
| 3. Degree / pole-bound table | **Confirmed [X]** (arithmetic): 152,424 / 2,823 / 152,442 and 148,752 / 2,755 / 148,770; also 45, 85, 1050, 12,600, 12, 87, 91,350, 23,814, 613,899 and the 3,031 / 2,963 of the weaker bound. deg H = 2409 / 2341 and deg_a U = 2501 / 2433 exactly (attained), deg_D U = 53, read from the identity files. The geometric arguments behind the bounds (degrees.md, README "A smaller global pole bound") were not checked. |
| 4. Fibre counts | **Confirmed [Q of the verifier output, X for the counting].** I-beta: 388 range files, indices 0..3879 disjoint and contiguous, **3,876 accepted fibres** (skipped 2/1, 1/2, 5/2, 7/4); 54 x 3,876 = 209,304 > 152,424. II-alpha: 381 files, indices 0..3809, **3,806 accepted fibres** (skipped 2/1, 1/2, 3/2, 5/3); 205,524 > 148,752. Every file ends with the summary line and the "seconds" line (written only after exit status 0), no `*.part` file, no `FAIL` file. The identity files used have the SHA-256 digests stated in the run notes, and their first lines equal the round-6 headers. |

No error found. Both hypotheses of the conditional result are met by our runs: 3,876 >= 2,823 and 3,806 >= 2,755
accepted fibres, each well above the new bound (and also above the earlier round-5 bounds 3,864 and 3,796).

## Additional checks

- [M] Our trace tau agrees with the identity: on three random fibres modulo 1,000,033 for each source,
  tau*U = H*C_D holds in the fibre algebra F_p[D]/C(a,D). This validates our tau against the one used to
  build the identity, and our source construction against the round-5 table (c = U/V, T = t/u and the six
  moments agree in the fibre algebra; the table's inverse pairing equals ours).
- [M] At the residue fibre the identity gives the same answer independently of the trace code: H(a0) = 0 and
  gcd(C(a0,.), U(a0,.)) has degree 53; the only node where U(a0,.) does not vanish is D = 923649 (I-beta),
  48245 (II-alpha).
- [M] Zero-scale factors R_d (README "Eliminating the actual headers"): at one simple place of each R_d
  (p = 2003 or 2027), gcd_D(P(0), Q(0)) is linear, its node has multiplicity e in C (e = 1 for R_30, R_9; e = 2
  for both R_12), the common scale there is exactly c^e, the remaining 54 - e nodes are squarefree and coprime
  to it, and tau has no zero on them. Two of the four places coincide with ChatGPT's; for both R_12 we used
  other places.
- Positive controls: each opening test finds 5 of 5 planted openings over F_p; the I-beta and II-alpha tests
  reject 5 of 5 random moment vectors.

## Not checked

- The pole-bound arguments themselves (Plücker degrees, the 45/85 intersection numbers as degree bounds, the
  surface self-intersection 12, the claim that 54 distinct zeros per fibre are counted) [Q].
- The argument that every physical source has C_D != 0 and its computations (`discriminant.cpp`, `split.cpp`,
  `critical.py`: Res_D(C, C_D) of degree 9305 and all critical fibres); the lifting argument from the
  residue place to characteristic zero [P, Q]. We checked only the computational inputs of that argument at the
  stated residues and at one place of each R_d.
- The exact verifier `exact.cpp` itself (checker A reruns ChatGPT's scripts; the run notes record a negative
  control). Our fibre count assumes its outputs are genuine.
- The opening formulas of the I-beta and II-alpha states (Section 3) are quoted from `bb/backward.py` [Q];
  our opposite I-beta / II-alpha tests use only the shape of the five high moments (a necessary condition),
  not ChatGPT's cubics.
- Ordinary II-beta/II-beta, which the claim leaves open.

Recommendation: commit this folder (`CHECK.md`, `NOTES.md`, `code/`, `data/`, `logs/`).
