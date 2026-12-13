# Check Q19 (c): the fixed-opening-fibre exclusion of the branch-2 regular curve, by ChatGPT's method with own code

Date: 2026-12-13. One checker (AI agent). Not peer reviewed. Source (read only):
`cgpt/order14-24/interior/last_pair/README.md`, "A1. Fixed opening fibres and orders at their branches", first
paragraph, and `fixed_bases.py` (read, not run or imported). Method, proofs, tables and reproduction: `NOTES.md`.
Code: `code/`. Logs: `logs/`. Context: FINDINGS 231, 251; `o14_branch2_a` (rerun [R]); `o14_qi_Q19_b` (exact
Puiseux check at 12 finite bases and k = oo; bases 12-15 left open).

Labels: [P] proved here by hand; [X] exact computation with own code (finite-field steps only where a [P] lemma
makes the conclusion exact); [M] modulo a prime only; [Q] quoted, not checked here; [R] rerun of someone else's
program.

## Claim

For each of the sixteen bases L (irreducible factors of Res_x(C, v_1) Res_x(C, v_5), `boundary-bases.json`): k = 0, 1
are forbidden openings; on each of the other fourteen, after exact removal of the factors of C(alpha, x) whose roots
kill an opening guard (x, v_1, v_5) or all seven cofactors, the remaining shape polynomial W has full degree at a
degree-one place and is coprime there to the homogeneous sextic discriminant; hence no end of the regular family on
that fibre has rank six and a repeated nonzero scale.

## Verdict

**Confirmed at all fourteen bases, including the four large ones (indices 12, 13, 14, 15; degrees 8, 8, 10, 16)**
[X, P], with one documentation gap in the README's justification (item 1 under "Problems").

| Base (index, degree) | removed roots (relative degree, by class) | surviving deg W (mine = ChatGPT's) | test at ChatGPT's place and two own places | label |
|---|---|---:|---|---|
| 0, 1 (2k-1) | n=0: 9 | 20 | gcd one at all 3 | [X, P] |
| 1, 1 (2k-3) | x: 3, q=0: 14 | 12 | gcd one at all 3 | [X, P]; q=0 roots [Q] |
| 2, 1 (3k-5) | x: 3, n=0: 2 | 24 | gcd one at all 3 | [X, P] |
| 3, 1 (6k-5) | x: 7 | 22 | gcd one at all 3 | [X, P] |
| 4, 1 (k) and 5, 1 (k-1) | forbidden openings | - | - | [Q] guards |
| 6, 1 (k-2) | x: 3, v1=0: 2 | 24 | gcd one at all 3 | [X, P] |
| 7, 2 | n=0: 9 | 20 | gcd one at all 3 | [X, P] |
| 8, 2 | x: 1, q=0: 16, m=n=0: 3 (+5 roots at x = oo) | 4 | gcd one at all 3 | [X, P]; q=0, m=n=0 roots [Q] |
| 9, 2 | n=0: 4 | 25 | gcd one at all 3 | [X, P] |
| 10, 2 | q=0: 14 | 15 | gcd one at all 3 | [X, P]; q=0 roots [Q] |
| 11, 3 | q=0: 7, m=n=0: 8 | 14 | gcd one at all 3 | [X, P]; q=0, m=n=0 roots [Q] |
| **12, 8** | n=0: 1 | **28** | gcd one at all 3 | **[X, P]** |
| **13, 8** | x: 1 | **28** | gcd one at all 3 | **[X, P]** |
| **14, 10** | m=n=0: 4 | **25** | gcd one at all 3 | **[X, P]**; m=n=0 roots [Q] |
| **15, 16** | v1=0: 1 | **28** | gcd one at all 3 | **[X, P]** |

Classes: x = 0 (chart guard); n = 0 with m, d, q nonzero (the only pencil member solving the flag equations is q,
so f_5 = 0); v1 = 0 with n != 0 (quintic proportional to v, f_1 = 0); q = 0 and m = n = 0 (v vanishes identically:
free pencil points, not examined by the fixed-fibre test; excluded by ChatGPT's separate one-end results [Q]).
No rank-only removals were needed. The number of distinct guarded rank-six residue roots at each place equals
ChatGPT's logged count at every base.

What each [X, P] entry means: every removed factor was verified exactly over K0 = Q(alpha) (zero remainder,
multiplied back, divides the guard polynomial); at each place (p, k0), k0 is a simple root of L mod p, p divides no
leading coefficient or denominator used, deg Wbar = deg W, and gcd(Wbar, Dbar) = 1, computed twice (D reduced
modulo Wbar by evaluation, and D(x) interpolated at 481 points as ChatGPT does). By the place lemma (NOTES.md,
Section 1, [P]) this gives gcd(W, D) = 1 over K0, i.e. no root of W, at any conjugate opening, carries a repeated
nonzero scale with rank six; the discriminant conventions (quintic: -a_5^2 Disc_5; double drop: 0) are identities
checked exactly [X].

## Argument audit [P] (details in NOTES.md, Section 1)

- Place lemma: a simple root k0 of L mod p with p not dividing lc(L) gives an embedding of K0 into Q_p; full degree of
  Wbar makes all roots of W integral, so a common root of W and D would reduce to a common root of Wbar and Dbar. p
  may divide disc(L); Dbar may drop degree. Correct.
- Repeated nonzero scale implies Disc_6 = 0 in all degree cases (full, quintic, double drop). Correct; the test is
  conservative (it also fails for repeated roots at c = 0).
- Removal of factors: sound wherever the quintic is proportional to v (n != 0); n = 0 points with m, d, q != 0 are
  inadmissible because the only solution of the flag equations is q (degree <= 4). At q = 0 and m = n = 0 points
  the shape v vanishes and the guard argument does not apply; see Problems, item 1.
- Points at x = infinity: not tested and not needed (x = c_9/c_4 is finite) [Q chart definition]. Degree drop of
  C(alpha, x) only at base 8 (5 roots at infinity) and k = 1.
- Galois conjugates: covered, because coprimality over K0 is independent of the embedding.
- ChatGPT's places: all 14 satisfy the conditions of the lemma (checked by my code).

## Controls [X]

- Positive control with a genuine repeated nonzero scale: P = the degree-279 irreducible factor of D_*(1/2, x)
  (coprime to m_0, m_6, v_1, v_5); W * P on the fibre k = 1/2 fails the test at three places with gcd degree 279,
  by both discriminant routes. W times a removed v_5 factor fails with gcd degree 3.
- Deletion control: at base 15, skipping the v_1 division leaves the v_1 = 0 root in W and the test fails at all
  three places (gcd degree 1). Other skipped divisions are taken over by another guard (the same roots kill several
  guards), as expected.
- Degree drop: places (17, 9) and (173, 87) at k = 1/2, where lc(W) vanishes mod p, are rejected.
- Discriminant identities; own minors against direct 7 x 6 determinants at random points; B(K, t^j) = 0 (j = 1..6),
  K(1) = K'(0) = 1.
- Agreement with `o14_qi_Q19_b` [X]: at the ten non-forbidden finite bases it enumerated, its skipped simple
  centres equal my W in degree and its multiple centres match my removed classes multiplicity by multiplicity; at
  k = 1 (control run with the opening guard ignored) likewise (W of degree 7, my test passes); at the targeted bases
  12 and 14 its centres (simple centre with v_5 = 0; multiplicity-4 centre) are my removed classes n=0: 1 and
  m=n=0: 4. Q19_b's factor numbering 8-15 agrees with `boundary-bases.json`.

## Problems found

1. **Unstated dependency in the README paragraph (documentation; minor to moderate).** On bases 1, 8, 10, 11, 14,
   removed roots of total relative degree 66 (with multiplicity) are points where the whole shape v vanishes
   (q = 0, or m = n = 0 at the three isolated pencil bases, which are exactly bases 8, 11, 14). `fixed_bases.py`
   removes them as "v_1 = 0", but there the quintic is not v and the quintics of the opening plane are not tested.
   Their exclusion needs ChatGPT's separate one-end results (isolated pencil bases; removal of q = 0 in "Fibres over
   isolated base points"), which the paragraph does not cite, and the sentence "This includes shapes on those fibres
   whose own two outer coefficients are units" overstates what this test covers. No counterexample; the branch-2
   conclusion is unaffected if those quoted results hold. Suggested correction: state the exclusion for ends with
   n != 0 (v_5 = n here) and cite the pencil-base and q = 0 exclusions for the remaining points.
2. No error found in `fixed_bases.py` (read only). Its C helper `jets.c` and its normal file were not checked; my
   computation does not use them.

## Cost

Exact divisions and place tests: 0.2-3 s per base (the degree-16 base needed 12 primes of 61 bits for its one
factor); each run is dominated by Julia start-up and compilation. Total under 15 core-minutes on the workstation,
peak memory under 1 GB. The slow generic gcds over number fields of `o14_qi_Q19_b` are avoided by finding
gcd candidates modulo primes and verifying only divisibility exactly.

## Files

`NOTES.md`; `code/ff.jl` (all arithmetic and the place test), `code/run.jl` (driver), `code/flagdata.jl`,
`code/classify.jl`, `code/classify2.jl` (removed-root classes), `code/controls.jl`, `code/launch.sh`,
`code/launch2.sh`; `data/regular_polys.txt` (team rebuild from `o14_branch2_b/jl/regular.jl`, same file as in
`o14_qi_Q19_b`), `data/boundary-bases.json` (copy of ChatGPT's base list); `logs/small1.log`, `small2.log`,
`small3.log`, `b12.log` ... `b15.log` (production), `classify.log`, `classify2.log`, `controls.log`,
`ctl_*.log` (controls). Recommendation: commit all of these.
