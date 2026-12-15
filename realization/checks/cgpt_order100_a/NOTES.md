# Check A of `cgpt/order100`: method and reproduction

Date: 2026-12-15. Checker A, reporting to the realization supervisor. Check B works independently; its folders were
not read. Verdicts are in `CHECK.md`. Labels: [P] proved (argument read and rederived here), [X] exact (over Q, or a
statement about Q proved by a computation in F_p as in Section 1), [M] computation modulo a prime, [I] ball
arithmetic, [N] numerical, [Q] quoted.

Checked: `cgpt/order100/` (README.md and the files it names) and `search/solutions/s769_p100_rational_1.txt`, both
untracked when checked; SHA-256 in `inputs.sha256` (with the files of `cgpt/order50/` that the recipe uses). The
claim's code was read to learn its choices; it was neither run nor imported. Its JSON seeds (`dense5.json`,
`initial.json` of `cgpt/order50/`) were read as data (copies in `data/`). All computations ran on the workstation;
large outputs stay there (Section 5).

## Notation

As in `realization/nonlinear/build/NOTES.md` and the checks of orders 50 and 60 (`../cgpt_order50_a/`,
`../cgpt_order60_a/`): P_k = polynomials of degree <= k; J = integration from 0; a stage has a node x (rational), a
degree k, a functional f on P_k (f[j] = value on t^j) and a valuation bound v; g and m are its integration and
multiplication predecessors (combinations of earlier signed rows whose functionals restricted to P_{k-1} are
f(J .) and f((t - x) .)). R_i is the signed row of stage i in unit-diagonal coordinates (R_i[i] = 1), z_i its stage
value, A the tableau of a block in these coordinates (Lemma A of the build notes in the form R A = G R). P0 = 1000003.
n = e = 49 (dense order of the predictor, degree of the correction), g = 40 marks, I = n + 1 - g = 10, d = 1,
pi = monic polynomial with the 40 marks as roots, psi(p) = int_0^1 pi(1 - t) p(t) dt.

## 1. Exact rational method, modular and ball replays

The construction is a straight-line program over Q once its discrete decisions are fixed: which rows and columns a
basis uses (pivots), whether a preparation gains rank, and the stopping rules that depend on these ranks. The claim
fixes every such decision by computing modulo P0 (README, "Exact coefficient specification"); the exact rational
method is *defined* by the program over Q with these decisions. My code (`code/o100.py`) records every decision in
the run modulo P0 (`r.choices`: 3,4xx pivot lists and flags, file on the workstation) and replays the same program,
with the same decisions, in other rings:

- **Modulo a prime p.** Claim: if every division and every matrix inversion of the replay succeeds in F_p, then every
  exact intermediate quantity lies in Z_(p) (the rationals whose denominator is prime to p) and the F_p value is its
  image under the ring homomorphism Z_(p) -> F_p. Proof by induction over the program: the inputs are rationals whose
  denominators are prime to p (else conv() fails); sums and products of elements of Z_(p) lie in Z_(p) and reduce to
  the sums and products of the images; if y in Z_(p) has a nonzero image, y is a unit of Z_(p) (its numerator is prime
  to p), so x/y lies in Z_(p) and reduces to the quotient of the images; a square matrix M over Z_(p) whose image is
  invertible has det M in Z_(p) with nonzero image, hence a unit, so M^{-1} = adj(M)/det M lies in Z_(p) and reduces
  to the inverse of the image. Consequences [X]: every matrix inverted in the construction is invertible over Q
  (387 inversions, up to 50 x 50), every z_i of the forward block is nonzero, every divisor x - c_l is nonzero, every
  entry of the terminal row reported nonzero modulo p is nonzero over Q, and the reduced tableau is the reduction of
  the exact rational tableau, so spancheck modulo p tests the exact tableau [M], and a nonzero residue of
  101 b.c^100 - 1 proves that the rational number is nonzero [X]. Equalities modulo p (the predecessor identities,
  row sums, bush conditions k <= 99) are only [M] by this argument.
- **Ball arithmetic** (arb, 20000 bits). Each ball encloses the exact quantity as long as no division by a ball
  containing 0 occurs and each inversion is certified (both are asserted). Used for the comparisons with ChatGPT's
  decimal and factored files and for the value of 101 b.c^100 - 1 [I].
- **Over Q.** The two seeds (the 124-row predictor of order 50 and the 28-row linear opening) are built and realized
  exactly. The replay of the remaining functionals over Q (`exactfun`) shows the heights: see `CHECK.md`.

Which zeros are exact. The proof needs some entries to be exactly zero: the entries of a signed row outside the
support of its multiplication predecessor (so that Lemma A's valuation and coincident-node conditions hold) and the
two zero entries of the terminal row (H3). As in the claim, these are *structural*: a support mask (an upper bound for
the support of R_i, the union of the masks of the rows in m and i itself) is propagated, and an entry outside the mask
is a sum of exact zeros. For the linear opening the masks are the exact supports computed over Q. This argument is [P]
(supports of linear combinations) plus [X] (the opening over Q).

Why the predecessor identities hold over Q [P]. Every identity is of one of four kinds: (a) a square solve against a
full basis (`fit`; the basis matrix is invertible over Q by the argument above, so w b = target holds on all
columns); (b) a preparation: the weights are solved from a square system that contains the residual equations of both
identities on every non-pivot column, and on the pivot columns the representation is forced; (c) the pipeline's
"previous row with coefficient 1" (moment chain, f_{i-1} = f_i((t - x_i) .) by construction) and the integration by
parts P J = sum_u J^{u+1} P^{(u)} with exact leading-term subtraction (checked to terminate with remainder zero); (d) in
the warm phase of the correction, exact fits over Q in the order-50 engine. Every identity is also checked in every
replay: equality modulo each of five primes and enclosure of 0 in balls (46,548 checks per replay).

## 2. What was built (`code/o100.py`)

Same recipe and same random calls as the claim (Python `random.Random` with seeds 3, 23, 17, 29, 31; nodes
draw/1009 from a counter that the fill preparations advance only on success; the claim's cache rule for bases):

1. Seed (exact, `code/stages.py` from the order-50/60 checks): `Random(3)`, `dense5.json`, the layers, finishes and
   extend step of `cgpt/order50/predictor.py`; 124 rows, dense order 24, six marks of valuation >= 25.
2. Forward block (380 stages): the seed copied into a stage system with origin of degree 65; 7 evaluations at i/1031
   (degree 24, valuation 25); 12 preparations of degree 25 with `Random(23)` until the valuation->=25 rows span P_24;
   the pipeline to K = 48 (`Random(17)`; 5 fill preparations); 10 descending preparations and 10 evaluations at j/1033
   (degree 49, valuation 50). Dense rows from `coefficients(48)` (rank 49).
3. Correction (360 stages, linear): `Random(29)`, `initial.json`, nine layers (28 rows), copied with exact supports;
   the pipeline with `Random(31)` (exact warm phase while the front is below the warm degree; 10 fill preparations);
   10 descending preparations, the base stage (functional psi_0, degree 49), 10 chain stages at j/1039 (degree 50,
   multiplication predecessor = previous chain stage with coefficient 1). `coefficients(49)` has rank 50.
4. Join (Theorem E, `join`): predictor interpolated to pass through the 11 existing marks, 29 evaluations of the
   predictor at the new marks, the reversed correction with z_s = rho_s / pi(1 - c_s) (= 1 where pi = 0), b2 = z
   (unit-diagonal normalization, as in the claim and as at orders 50 and 60).

## 3. Results

See `CHECK.md` (verdicts) and `logs/` (outputs).

## 4. How to reproduce (workstation, one core each)

```sh
cd code   # needs python-flint 0.9 and data/ (copies of cgpt/order50/dense5.json, initial.json)
python3 o100.py choose ../runs/r                    # decisions modulo 1000003, writes r.choices, r_mod1000003.txt; 2 min
python3 o100.py modp P ../runs/r                    # replay modulo P with the recorded decisions; 36 s
python3 o100.py exactseed                           # both seeds realized over Q
python3 o100.py exactfun ../runs/r.choices SECONDS  # functionals over Q with the recorded decisions (heights)
python3 o100.py perturb g|m STAGE ../runs/r.choices # controls: a perturbed weight must be rejected
python3 ballrun.py 20000 ../runs/r.choices s769_p100_factors.zip s769_p100_rational_1.txt ../runs/ball20000
python3 taylor100.py ../runs/ball20000_zip_tableau.pkl 8192 101       # Taylor test of the archive's tableau
python3 taylor100.py s769_p100_rational_1.txt 8192 6                  # low-order test of the decimal file
python3 ../../tools/spancheck/spancheck.py ../runs/r_modP.txt 100 P   # all trees through order 100 modulo P
```
