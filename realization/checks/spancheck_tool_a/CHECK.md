# Check A of the span-closure order verifier `realization/checks/tools/spancheck/`

Date: 2026-12-12. Checker A (proof and code), independent of checker B; no coordination. The tool's folder was not
edited. Everything here is in `realization/checks/spancheck_tool_a/` (`code/`, `inputs/`, `logs/`). Laptop only
(under 1 minute per run); no workstation jobs.

Labels: [P] checked by hand, [X] exact computation (over Q, Q[x]/(g), a tower algebra, or in the finite field F_P when
the statement being tested is about the algorithm over F_P), [M] modulo a prime as evidence for a statement over Q,
[Q] quoted (location given), [H] judgment.

Notation as in the tool's `NOTES.md` Section 0: s stages, A, b; P (in the tool, `p` in NOTES) the order checked;
grade gr(t) = |t| - 1; J(t) = (u(t), (|t|/gamma(t)) x^{gr t}) the joint vector in V = R^s (+) R[x]/(x^p); E, M, l the
extension, the product and the functional.

## Verdicts

| item | verdict |
|---|---|
| Proof of the span-closure lemma, NOTES Section 1 | **correct** [P]; no gap found; remarks R1-R3 below |
| `spancheck.py` `check()` against the proof (scheduling, retention, F1, F2, early exit, unit residuals) | **correct** [P], confirmed by 3990 random/adversarial comparisons with my own brute force [X], 0 discrepancies; positive controls (6 mutants) all detected |
| `rings.py`: Q[x]/(g) arithmetic, splitting (dynamic evaluation), Sturm count and root choice, F_P, Miller-Rabin, roots mod P, tower algebras | **correct** [P]/[X]; CRT test (583 runs, 81 with splits) 0 discrepancies; tower arithmetic agrees with evaluation at all complex points; roots mod P and primality agree with brute force |
| `tabio.py`: exact parsing (decimals, p/q, both rational layouts, field/root, var/tower) | **correct** [X] on the cases tried; all malformed inputs tried fail with exit 2 |
| Exit codes 0/1/2 | **not as documented**: unexpected exceptions also exit with 1 (correction C1) |
| Silent failure modes (wrong in-span decision, dropped entry, root in the wrong factor) | **none found** in the mathematics; two small silent CLI issues (C2, C4) |
| README claims | accurate except C1, C3, C6 |
| Proposed CLAUDE.md fragment "for tableaux with exact entries ... Not for floating-point tableaux" | accurate as far as given (I saw only this fragment, not the full paragraph); suggestions in Section 5 |
| NOTES Section 2 (review of check B's first implementation) | correct, but incomplete on the parser (C7); check B's committed results are not affected [H, reason given] |

## 1. The proof (NOTES Section 1), line by line [P]

- **(H)**: 1, ..., p units. Needed exactly where stated: I uses 1/(k+1) for k <= p-2, l uses 1/(k+1) for k <= p-1,
  so 1/1, ..., 1/p; 1/gamma(t) enters only through (J3). Equivalent to Zhang's "p! is a unit" [Q] (Zhang README
  line 3). In the code, 1/k (k <= p) is formed by `R.from_rational`, which raises for F_P with P <= p even when
  `check()` is called as a library function (fail fast).
- **Joint vectors and identities.** e(t) = |t|/gamma(t) = 1/prod gamma(t_i). (J1): the polynomial part of E(J(t))
  is e(t) x^{|t|}/|t| and e([t]) = (|t|+1)/((|t|+1) gamma(t)) = e(t)/|t|; no truncation since |t| - 1 <= p - 2.
  (J2): u(t . t') = u(t) o u(t') by definition, e(t . t') = e(t) e(t'), degree gr t + gr t' <= p - 1.
  (J3): integral_0^1 e(t) x^{|t|-1} = e(t)/|t| = 1/gamma(t). All three correct.
- **Decomposition**: one root child gives [t']; two or more give t_1 . t_2 with both grades >= 1, grades adding.
  Correct.
- **F1** (candidate vectors are J of their trees): induction over scheduling; truncation never acts because
  scheduled grades are <= p-1 and E is applied only to grades <= p-2. Correct. In the code `ext` drops the
  x^{p-1} term (`range(p - 1)`) and `prod` keeps i + j <= p-1, matching E and M; the stored vectors are the unreduced
  J(t) (`insert` works on a copy).
- **F2** (grade monotonicity): E adds 1, M adds gr(c') >= 1, so a candidate of grade g is scheduled while a
  candidate of grade < g is being processed; the heap pops the smallest grade. Correct. The mutant without grade
  order (FIFO) is detected by the comparisons (mut2, Section 3), so F2 is not a formality.
- **Lemma 1**: the induction is complete: the extension case uses linearity of E and that E(J(r)) was scheduled at
  grade gr r + 1 <= g; the product case uses bilinearity, the leaf as identity of M, and that M(J(r), J(q)) was
  scheduled when the later of r, q was retained (code: products with retained indices 1..k, itself included).
  Discarded candidates lie in the span of earlier retained ones, all of grade <= their own. Correct.
- **Theorem (a), (b) (early exit)**: (b) uses (a) with g-1, valid because all candidates of grade < g were
  processed (F2) and all retained ones passed; a discarded candidate of grade g processed before t is in the span
  of retained candidates that passed, so it also passes; and if some tree of order g+1 fails, Lemma 1 forces a
  retained candidate of grade g with l != 0. The failing candidate is an actual tree (F1) and its residual is its
  condition (J3). Correct: "smallest failing order" and "an actual failing tree" both hold.
- **(c) size bound**: retained vectors independent (field) or with unit pivots in distinct columns (ring), so at
  most s+p, at most s+p-1 nonleaf; candidates <= 1 + (s+p) + (s+p-1)(s+p)/2, equal to Zhang's bound [Q].
  Correct; checked on every random case (Section 3).
- **Ring version**: with unit pivots and a fully reduced echelon basis, remainder 0 implies membership in the
  R-span (the direction soundness needs); with pivots in distinct columns and full reduction the converse also
  holds. A unit residual rho has phi(rho) != 0 for every ring homomorphism phi, so a failure at order q with a unit
  residual gives first failing order q at every point. Correct.
- **Mod P statement (NOTES Section 3, README)**: "a failure proves the residual is nonzero in the exact ring" is
  correct, but it also uses that the leading coefficient of m is a P-unit (Gauss's lemma: then m Q[x] intersected
  with the P-integral polynomials is m times P-integral polynomials, so phi(rho) != 0 implies rho != 0 mod m). The
  code enforces this (`leading coefficient of m is divisible by P` error); the notes do not mention it (C8). For a
  non-squarefree m the statement "fails at some point" still holds: phi kills nilpotents, so phi(rho) != 0 implies
  rho is not in the radical [P].

Remarks (no error, wording only):
- R1. Lemma 1 and Theorem (a) are about a run that processed every candidate of grade <= g; under early exit they
  are applied only below the failing grade. The proof of (b) does this correctly; one sentence in Lemma 1 ("for a
  run in which all candidates of grade <= g were processed") would make it explicit.
- R2. The conditions are those of the autonomous form (u(leaf) = 1, c = A1 implicitly); the tool never reads c.
  This is the standard set of rooted-tree conditions, but the notes and README should say it (C5).
- R3. Adversarial examples showing that each clause of the algorithm is needed (from the mutant runs, `logs/mutants.log`):
  (i) without the product of a candidate with itself, the 3-stage tableau A = diag(1/3, 0, 0), b = (3/2, -3/2, 1)
  is reported to have order 3, while the tree [*,*] fails (b.c^2 = 1/6, not 1/3; b.1, b.c, b.Ac are exact) [X];
  (ii) with the span test on the stage part u(t) only (dropping the polynomial part), explicit Euler (A = [0],
  b = [1]) is reported to have order 5 [X]; (iii) without grade order, wrong first-failure reports occur
  (14 of 100 planted cases) [X].

## 2. Code review against the proof

`spancheck.py` [P]:
- `check()`: leaf inserted and tested first (failure at order 1 reported with tree `*`); `push` only for grades
  <= p-1; heap key (grade, counter) unique, so grades never decrease and ties follow scheduling order; on
  retention: extension at g+1 and products with retained indices 1..k (nonleaf, itself included); l tested only on
  retained candidates; `failure()` requires the residual to be a unit (`inv_or_split`), else Split/NotUnit.
  `insert()`: reduction against a fully reduced echelon basis with pivot entries 1; the new pivot is the first
  nonzero entry of the remainder, necessarily a non-pivot column; old rows are updated at that column, which keeps
  every row zero left of its pivot. Correct.
- `run_exact_nf()`: m -> monic -> squarefree part g0; root line: endpoints must not be roots, Sturm count on
  (lo, hi] must be 1; on Split(h): q = g/h, gcd(h, q) = 1 because g is squarefree; with a root line it keeps the
  unique factor with a sign change on [lo, hi] (exactly one factor has the simple root theta* in the interval and
  the other has none, so exactly one changes sign), restarting from scratch; without a root line both factors are
  checked. Correct; a wrong-factor mutant is detected (mut5).
- Mod-P path: P must exceed p, be a probable prime, the leading coefficient of m a P-unit, every coefficient
  P-integral (ZeroDivisionError -> exit 2), and `--root-mod r` is verified to be a root. Correct.
- Exit codes: see C1, C2, C4.

`rings.py` [P], [X]:
- `NumberRing`: elements (integer numerators, positive denominator, gcd 1), always reduced to degree < d, so
  `is_zero` is exact; residues x^k mod g for k = d..2d-2 are computed correctly; d = 1 handled separately;
  `inv_or_split` by the extended Euclidean algorithm, Split(h) with h = gcd(a, g) proper. `squarefree_part` = m/gcd(m, m')
  (characteristic 0). `sturm_count`: standard Sturm sequence, zeros dropped, valid on (lo, hi].
- `PrimeField`, `is_probable_prime` (20 prime bases; deterministic below 3.3e24, since the first 13 prime bases already
  suffice there): agrees with trial division below 2e5 and rejects the composite strong pseudoprimes 3825123056546413051,
  318665857834031151167461 and 3317044064679887385961981 (compositeness confirmed by factoring) [X] (`logs/test_roots_mod_p.log`).
- `roots_mod_p` (gcd with x^P - x, then random equal-degree splitting): agrees with exhaustive search for up to
  1200 random polynomials (degrees 1-8, many with repeated or fully split roots) modulo 3, 5, 7, 11, 101, 1009 [X].
- Towers (`build_tower`, `AlgebraRing`): structure constants reduce y^t from the top using the monic relation;
  units by solving the multiplication system exactly; a singular system raises NotUnit (exit 2). Checked against
  evaluation at every complex point (50 digits) of three towers of dimensions 4, 6 and 12 (homomorphism property
  for products and sums, a * inv(a) = 1 exactly, `dot` = sum of products): 0 failures; positive control (one
  structure constant changed by 1/7): 448 failures detected (`logs/test_tower_ring.log`) [N] for the evaluation
  comparisons, [X] for a * inv(a) = 1.

`tabio.py` [X] (`inputs/parse1.txt`, `parse2.txt`, `logs/cli_checks.log`):
- `0.1` -> 1/10, `1.5e-3` -> 3/2000, `-7/21` -> -1/3, `.5`, `1.`, `1E2`, `+0.5`, `-0.0`, `2/4`, inline comments: all
  exact. Expressions: `2e1` = 20, `1.5e-1*k`, `-(k + r)^2 / 4`, `- -r`, `(1 - k)/2`: parsed correctly into exact
  sparse polynomials; implicit multiplication and division by a non-constant are errors.
- Rejected with exit 2, as documented: duplicate entry, unknown line (`c 2 0.5`), index 0, two values without a
  field line, field line after entries, field of degree 0, root interval with an endpoint at a root or with two
  roots, non-monic var relation, tower with a zero divisor.

## 3. Computations [X]

All with my own brute force `code/brute_a.py` (tree generator checked against A000081 through order 9; elementary
weights and residuals over Q or F_P), not the tool's `tests/brute.py`.

`code/compare_random.py` checks per case: pass/fail agree; first failing order agrees; the reported tree is a
tree of that order that fails in brute force, with the same residual; evaluated <= 1 + (s+P) + (s+P-1)(s+P)/2 and
retained <= s+P; and (with `--no-test` behavior, test=False) the number of retained candidates of grade <= g equals
rank{J(t) : gr t <= g} for every g (Lemma 1 as an equality, field case). Tableaux: explicit, DIRK and full A with
entries from small sets (repeated rows, zero rows), b solved exactly so that a chosen set of conditions holds
(all trees through a random order, plus a random subset of the next order, or all but one tree of the next order:
a single planted failing tree).

| mode | field | s, P | cases | discrepancies | outcomes |
|---|---|---|---|---|---|
| fp | F_11, F_13, F_17 | s 1-7, P 2-8 | 1500 | 0 | fail at 1-5, 132 pass |
| fpbig | same | s 8-24, P 2-7 | 1700 | 0 | fail at 1-5, 349 pass |
| q | Q | s 1-8, P 2-7 | 400 | 0 | fail at 1-5, 43 pass |
| planted (one failing tree) | Q | s 6-14, P 2-6 | 200 | 0 | fail at 1-5, 32 pass |
| fpdeep, fpdeep2 | F_11..F_103 | s 40-95, P 6-8 | 190 | 0 | includes 65 failures at order 6, 12 at order 7 |

`code/compare_crt.py`: m = prod (x - r_k) with 2-4 distinct rational r_k, entries built by Lagrange interpolation
from 2-4 rational tableaux (repeated or differing in one entry), so that Q[x]/(m) = Q^K and the method at r_k is
known. 150 cases, 583 runs, 81 cases with at least one split: with a root line isolating r_k the tool keeps the
factor containing r_k and reports exactly the brute-force result of component k; without a root line every
reported factor agrees with brute force at each of its roots, and the factors cover all roots. 0 discrepancies.

Positive controls (`code/make_mutants.py`, `logs/mutants.log`): mut1 (no product with itself), mut2 (no grade
order), mut3 (span test on u(t) only), mut4 (only self-products), mut5 (wrong factor kept after a split), mut6 (no
unit check of the failing residual): all detected (e.g. mut1: 150/200 Q cases, 92/100 planted; mut2: 14/100
planted; mut6: 68 discrepancies in 60 CRT cases; mut5 stops with "root tracking failed").

README examples rerun (`logs/readme_examples.log`): RK4 fails at 5 with residual 1/80 as printed in README;
certify18 holds through 11, fails at 12 (unit residual); Zhang's DIRK tower holds through 10, fails at 11;
`cgpt_s58_p21_nf.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) modulo the auto prime 1000000009: all 8 roots hold through 21 and fail at 22 [M]
(0.6 s). These agree with the tool's NOTES Section 4 [Q].

## 4. Corrections (numbered)

1. **C1 (medium): exit status 1 is not reserved for "a condition fails".** Any exception not in the caught list
   (`TableauError, ValueError, ZeroDivisionError, RuntimeError, NotUnit`) ends the program with Python's status 1:
   a missing file (FileNotFoundError), `--perturb 99 1 1` (IndexError), `--root-mod` without a value (IndexError),
   the `assert` in `run_exact_nf`, and MemoryError under `ulimit -v` (`logs/cli_checks.log` [X]). A script or agent
   that reads status 1 as "the tableau fails" is misled. Fix: in `__main__`, catch `Exception` and `MemoryError`
   and exit 2 (or 3 for internal errors); the README's exit-status line is inaccurate until then.
2. **C2 (low): `--perturb` with an index < 1 perturbs another entry silently** (Python negative indexing):
   `--perturb 0 1 1` changes a_{s,1} and prints `a_0,1` (`logs/cli_checks.log`). Check 1 <= i, j <= s.
3. **C3 (low): the "(about ...)" value of a failing residual is evaluated at the midpoint of the root interval, not
   at theta*.** With `root 1 2` for sqrt 2 and residual theta - 1 = 0.414, it prints "about 5.000e-01"
   (`inputs/nf_approx_midpoint.txt`). The converted inputs use intervals of width 1e-30 to 1e-54, so their printed
   values are fine. Fix: shrink the interval by bisection on the sign of g first, or say "at the midpoint of the
   root interval".
4. **C4 (low): `--root-mod` is silently ignored** for rational tableaux and towers (and without PRIME). Make it an
   error there.
5. **C5 (documentation): state that the conditions checked are those of the autonomous form** (u(leaf) = 1, i.e.
   c = A1; c is never read, and a `c` line is an error). For a tableau whose intended c differs from A1 the result
   is about the autonomous conditions only.
6. **C6 (low/doc): the floating-point warning misses many float64 values.** It counts mantissa digits after the
   decimal point, so `1.2345678901234567e-05` (16) and `0.1234567890123456` (16) give no warning, although both
   are float64 representations. Either count significant digits (warn at >= 15) or call the warning a heuristic in
   the README ("warns when an entry has more than 16 decimals" is literally true only for plain decimals).
7. **C7 (NOTES Section 2, documentation): check B's `rkcore.read_tableau` has two more silent behaviors** besides
   duplicate overwrites: extra tokens are ignored (`a 2 1 1/2 0.7` is read as 1/2) and index 0 is accepted with
   Python negative indexing (`a 2 0 1/2` sets a_{2,2}); demonstrated with `inputs/checkB_extra_tokens.txt` and
   `checkB_index0.txt` (check B reports order 2 failing where the intended tableau has order 2). Check B's committed
   results are not affected [H]: the new tool rejects such lines and parsed the same files (oddGBS, pipe_exact)
   with identical results (tool NOTES Section 4 [Q]).
8. **C8 (NOTES Section 3, documentation): the mod-P failure statement also needs the leading coefficient of m to
   be a P-unit** (enforced by the code); and without a root line, exit status 1 means a failure at the roots of at
   least one factor (the output says which), which the README could state.
9. **C9 (low, converter): `convert/cgpt_json.py` prints the largest numerical difference from the decimal tableau
   but does not stop when it is large**; add a bound (e.g. 1e-30) so that a wrong export or a wrong theta fails
   fast. JSON float values (if any) would be read as binary rationals silently; reject non-string non-integer values.
10. **C10 (note): the rkjit layout is identified by count only.** A file with the strict lower part of A for s
    stages and no b has s(s-1)/2 = s'(s'+1)/2 numbers with s' = s-1 and is read as an (s-1)-stage tableau with b =
    the last row of A. This gives a wrong tableau without an error (usually a low-order failure; for FSAL methods
    it is the intended method). One sentence in the README suffices.

None of C1-C10 changes a result the tool reported in its NOTES (all were read from the printed text, and the inputs
used have valid indices and narrow root intervals) [H].

## 5. README claims and the proposed CLAUDE.md fragment

- README "What it certifies": accurate [P]: rational passes and failures are exact; passes in Q[x]/(g) hold at
  every root of the final modulus; failures are reported only with unit residuals; tower passes hold at every point
  when no zero divisor is met; mod-P passes are evidence only and failures prove the residual nonzero in the exact
  ring (with C8). "The proof needs 1, ..., P to be units" is correct.
- README "Not for floating-point tableaux": accurate and well argued: soundness rests on exact in-span decisions,
  and a wrong "in the span" drops all trees built from the candidate (mut3 shows how badly a wrong span test can
  overstate the order).
- Exit status line: inaccurate until C1 is fixed. Typical output line: reproduced exactly for RK4.
- Proposed CLAUDE.md paragraph: I had only the fragment "for tableaux with exact entries ... Not for
  floating-point tableaux". That much is accurate. Suggested content for the full paragraph [H]: use
  `realization/checks/tools/spancheck/spancheck.py` for all-trees order checks of tableaux with exact entries
  (rationals, Q[x]/(m) with a root line, towers), labeled [X]; the `PRIME` mode is [M] evidence for a pass; the
  conditions are the autonomous rooted-tree conditions (c = A1); read the printed result line, not only the exit
  status (until C1 is fixed); not for floating-point tableaux.

## 6. Reproduce

From `realization/checks/spancheck_tool_a/` (laptop, each under 1 minute, pure Python 3; `test_tower_ring.py` needs
mpmath):

```sh
python3 code/make_mutants.py                       # generated mutants (do not commit)
python3 code/compare_random.py fp 1500 11          # also: fpbig 200 12, q 400 13, planted 200 14, fpdeep 40 21,
                                                   #       fpbig 1500 22, fpdeep2 150 42
python3 code/compare_crt.py 150 31
SPANMOD=mut1_noself python3 code/compare_random.py q 200 3     # positive controls; mut5, mut6 with compare_crt.py
python3 code/test_tower_ring.py; python3 code/test_roots_mod_p.py
bash code/run_cli_checks.sh
```
