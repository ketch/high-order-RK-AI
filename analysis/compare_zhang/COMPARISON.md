# Our lower-bound proof vs. D. K. Zhang's `dzhang314/RKResearch`

Zhang comparison agent, 2026-12-04. Read-only comparison; nothing was built or run in Zhang's repository.

## Notation

- (p,s) = (order, stages); s_min(p) = fewest stages of an explicit RK method of order p.
- Spine tree: every vertex has at most one non-leaf child. Its condition is b^T w c = ∫ ω (w·t) for a
  word w in A, C = diag(c).
- Sp_n(p,s): the spine conditions of order ≤ p on s stages with weight ω = (1-t)^n/n!.
  F(n,p,s): "every point of Sp_n(p,s) has c_s = 1". (A) = F(m,8,11), (B) = F(n,9,12) for all integers ≥ 0.
- Zhang's ℓ_m(P) = (1/m!) ∫_0^1 (1-X)^m P(X) dX. This is our weight with m = n. His "row exact for ℓ_m
  through size r" means the conditions for **all** rooted trees of size ≤ r with that weight. "Shift m" = weight ℓ_m.
- Zhang's d = g = Ac - c²/2 (stage-order-2 defect vector). A stage is "off" if d_i ≠ 0 and "clean" otherwise.
  The "off census" counts distinct clocks (abscissae) of each kind.
- Zhang's E_g = span of rooted stage vectors through degree g. F_g = the vectors in E_g whose exact polynomial
  is zero (right defects). V_j = reverse rows generated from h_1 = (m+1)LA - LY and h_2, with Y = I - C.
  Note h_1 = (m+1) times our left defect δ^T = b^T[A - (I-C)/(n+1)].
- Columns of Zhang's table: "ring" = every nonzero commutative ring; "char 0" = every characteristic-0 field;
  "ordered" = every ordered field, including ℝ.

## Sources and limits

- Zhang: the workstation clone `~/rk_lean_ext/RKResearch` is at HEAD `d325941d9`, dated 2026-11-30. I also
  read the upstream `ai-generated/lower-bounds/README.md` through the GitHub API (default branch, pushed
  2026-12-04 13:58 UTC). Upstream had at least 1000 commits between 2026-12-03 13:34 and 2026-12-04 14:02 UTC.
  A result added after 2026-11-30 and not listed in the upstream README could be missing here. In rows 8-12, the
  upstream table differs from the clone only in the order-8 SDIRK entries and the order-12 ordered-field ERK entry (18 -> 19).
- Ours: FINDINGS 24-31, `stage_bounds.md`, `explainers/lowerbound.tex`, `analysis/proof/NOTES.md`
  (Secs. 0-13), `analysis/proof/CHECK_*.md`, `cgpt/right-cut-proof*.md`, `lean/`.
- I read Zhang's statements and the parts of his proofs named below. I did not check any of his proofs.

## Summary table

"Verified" = I read it in the files cited. "Inferred" = my reading or judgment, not stated in his files.

| Item | Ours | Zhang (files read) | Already in Zhang? |
|---|---|---|---|
| s_min(9) ≥ 13 over ℝ / ordered fields | Proof on paper + one symbolic elimination; agent-checked; Lean only conditional | Lean theorem, ordered fields, no `sorry` (claimed); written manuscript not in repo | **Yes** (verified). His is machine-checked; ours is not |
| s_min(9) ≥ 13 over every char-0 field (e.g. ℂ) | Claimed "works over ℂ"; depends on Butcher 1985 holding over ℂ (being checked by another agent) | **Not claimed**: char-0 and ring entries at order 9 are 12, upstream too | **No** (verified), *if* our proof holds over ℂ |
| Infeasibility of the **spine subsystem** at (9,12) | Yes: only spine conditions are used | No statement about spine or other subsystems; his order-9 proof assumes all rooted trees and uses non-spine products such as g∘h | **No** (verified for the files read) |
| Weighted Sp_n(9,12) = ∅ for every integer n | Yes (spine only) | All-tree analogue: m = 0 (ordered, Lean); m = 1, 2 (char 0, written proofs with Lean-checked scalar steps); no m ≥ 3 at size 9 found | Partly (m ≤ 2, all trees) |
| s ≥ p+4 at p = 10 | Yes (peeling) | 14 over every ring (written, `01`); 15 over ordered fields (written, exact certificates) | **Yes, equal or stronger** (written, not Lean) |
| s ≥ p+4 for every p ≥ 11 | Yes | ⌈3p/2⌉-1 for p ≥ 10 (`01`), ⌈3p/2⌉ for p ≥ 11 (`07`/`08`), every ring, written; p = 11 (17) also in Lean (char 0) | **Yes, stronger** (verified statements; proofs not checked) |
| Uniform-in-p argument | Peeling + (A), (B) for all n + Butcher 1985 | Yes: `01`, `06`, `07`, `08` are uniform in r and m | Yes (different argument) |
| Peeling with (1-t)^n weights | Lemma 1 | b^T A^m is exact for ℓ_m (`01`, `07`) | Yes (same idea) |
| Left/right cuts, rank count | Lemma Rank, cut at one interface | Forward flags E_g, F_g and reverse flags V_j; XJ - JX = J² | Same principle; our specific cut lemmas not found |
| c_s = 1 forced at the boundary | (B) = F(n,9,12) (spine) | FourTap: c_12 = 1 and (m+1)βA = β(I-C) at weighted size 9, every m, all trees | Yes for all trees (stronger conclusion: full D(1) rows) |
| Use of Butcher 1985 | Essential (Sp_{n+1}(8,10) = ∅) | Not used: "only the publication/abstract was available"; own Lean order-8 proof over every ring | No; different route |
| Linear non-autonomous corollary (if FINDINGS 14 holds) | Spine = conditions for y' = M(t)y (unverified) | No mention of linear or non-autonomous problems | **No** (verified absence by grep). Literature not checked |
| Exact (11,18) method | Certified, Lobatto-7 field | Exact real-algebraic 17-stage method, Lean-certified | Superseded as a bound |
| Split-pair mechanism | 18-stage designs | 17-stage witness: "A strict repeated clock carrying two different errors", split weights | Yes, essentially (inferred) |
| c_s = 1 at the minimal s for actual methods (FINDINGS 18, numerical) | Numerical observation | c_s = 1 proved only inside hypothetical equality-case tableaux | Not found as an observation about actual methods |
| Fast evaluators | Engineering, based on Zhang's own instruction-table approach | (his numerical tools are in other repos, not compared) | Not a mathematical result; not compared |

## Q1. Subsystems: spine, weighted spine, and non-spine trees

**Verified.**
- Zhang's order-9 theorem assumes all rooted-tree conditions. `ai-generated/lean/RKCert/ERKOrderNineOrderedComplete.lean`:
  hypothesis `(ho : HasTreeOrderAtLeast A b 9)`, over `[Field K] [LinearOrder K] [IsStrictOrderedRing K]`.
  The newer version `RKCert/ReviewedNative/OrderNineExplicitThirteen.lean` assumes `RKResearch.HasOrder 9 A b`,
  again all rooted trees (README-REVIEWED-ORDER9-EXPLICIT-THIRTEEN.md: "a lower bound for the reviewed
  rooted-tree conditions over every ordered field").
- The proof uses products of defect vectors, which are conditions of non-spine trees (a vertex with two
  non-leaf children). `lean/checks/README-native-order9-paid.md`: "`OneOffDefectSeparation` then proves pointwise
  `g A * h A = 0`". In the weighted single-off proof (`research/WEIGHTED-ORDER-NINE-SINGLE-OFF.md`):
  "the eleven genuine coefficients of P(c)+αg+hQ_2(c)+τgh, all rooted". The general counting proof
  (`lower-bounds/paid-beta/01-PAID-GRADE-FIVE-SURPLUS.md`) uses "Since d²∈F_4", also a non-spine product.
- The case structure is the off/clean census: `lean/ERK-ORDER-NINE-PHYSICAL-CHART.md` lists the branches
  (one off clock; five off and six clean; five off and five clean; seven off; six off and five clean; eight or more
  off). It is defined by the quadratic defect d, and the census arguments multiply defects.
- grep of all `.md` files in the clone for "spine", "linear non-autonomous", "time-dependent linear": "spine"
  occurs only as a Lean packet name ("graded-spine") and in SDIRK construction notes. Nothing states or proves
  infeasibility of the spine subsystem or of any other proper subsystem of the order conditions.
- Weighted systems with Zhang's ℓ_m (our (1-t)^n/n!) are prominent, but always with all trees:
  - `research/WEIGHTED-ORDER-NINE-SHIFT-ONE-ATLAS.md`: shift one, size nine, last nonzero position ≥ 13 "over any
    characteristic-zero field"; "**not** a native Lean proof of the weighted rooted bridge".
  - `research/WEIGHTED-ORDER-NINE-SINGLE-OFF.md` with the other WEIGHTED-ORDER-NINE files: "shift-two weighted
    size-nine stage floor of 13" over characteristic 0. The scalar arithmetic is checked in Lean; the rank
    "bridge" is written.
  - `research/WEIGHTED-ORDER-NINE-FOUR-TAP.md`: every m, any field with (m+9)! ≠ 0. A 12-stage weighted
    size-9 row forces "c_{12}=1, c_8=c_9≠1" and (m+1)βA = β(I-C). This is the all-tree analogue of our (B),
    with the stronger conclusion D(1) on full rows.
  - I found no weighted size-9 floor for m ≥ 3. He doesn't need one: his ordinary bounds for p ≥ 10 come from `01`/`07`/`08`.

**Answer.** Nothing in his repository shows infeasibility of a subsystem comparable to the spine system at (9,12),
or of weighted spine systems. His order-9 proofs assume, and use, conditions outside the spine family. Logically,
our Sp_0(9,12) = ∅ implies his ordered-field order-9 theorem (order 9 implies the spine conditions), but not
conversely. (Inferred) Whether his argument could be rewritten with spine trees only is unknown; it relies on the
Hadamard-product identities above.

## Q2. Uniform-in-p results, the ⌈3r/2⌉ bound, and p = 9, 10

**Verified (statements read; proofs not checked).**
- `paid-beta/01-PAID-GRADE-FIVE-SURPLUS.md`: for m ≥ 0, r ≥ 10, any field with (m+r)! ≠ 0, a row exact for
  ℓ_m on all rooted profiles through size r forces n ≥ ⌈3r/2⌉-1. Ordinary methods of order p ≥ 10 over any
  nonzero commutative ring need ⌈3p/2⌉-1 stages, by passing to a residue field. "This is a mathematical proof,
  not a claim of new Lean coverage." Its inequality (1), "for any r≥5", gives ⌈3r/2⌉-2, which is 12 at r = 9.
- `paid-beta/07-WEIGHTED-DETECTOR-STAGE-BOUND.md` (r ≥ 13) and `08-ORDER-ELEVEN-THRESHOLD.md` (r ≥ 11): last
  nonzero position ≥ ⌈3r/2⌉ for an ℓ_m-exact row on all rooted trees, fields with (m+r)! ≠ 0. Ordinary methods
  over every nonzero commutative ring follow in the same way. 07: "This is a mathematical proof, not a Lean certificate."
  08: "The proof is not yet formalized in Lean." Both rely on further written results (penultimate-tap theorem,
  clock-closure theorem, reverse clock charts, the dense-width theorem in `research/erk-dense-width`).
- `06-ODD-EXPLICIT-STAGE-BOUND.md`: order 2d+1, d ≥ 6: s ≥ 3d+2 over any nonzero commutative ring; written.
- Order 11 alone is in Lean: `lean/evidence/erk11-native-unrestricted-floor/README.md`, 17 ≤ s from
  `HasOrder 11`: "It holds over any characteristic-zero field". There is also the Palomar real version
  (`palomar/erk11`), which the other agent is checking.
- p = 9: table row "| 9 | 12 / 10 / 13 | 12 / 10 / 13 | 13 / 10 / 13 |" (ERK/DIRK/SDIRK per column; ERK entries
  12, 12, 13), the same upstream on 2026-12-04. The 13 is the ordered-field Lean theorem. The 12s are inequality (1).
- p = 10: 14 / 14 / 15. The README says the stronger entries at orders 10-20 "have not yet been formalized in Lean".
  The 15 is a written case split with exact certificates, "not yet a single Lean theorem"
  (`research/erk10-real-minimum-dispatch`).

**Arithmetic.** ⌈3p/2⌉-1 ≥ p+4 iff p ≥ 10 (p = 10: 14 = 14). ⌈3p/2⌉ ≥ p+4 iff p ≥ 8, but `08` needs r ≥ 11. So his
written results give at least p+4 for every p ≥ 10: equal to ours at p = 10, larger for p ≥ 11.

**Answer.** Yes, he has a uniform-in-p argument (written, over rings, all trees). If it is correct, our p+4 adds
nothing for p ≥ 10. p = 9 is covered only over ordered fields (Lean). p = 10 is 14 in all columns (written) and 15 over
ordered fields (written + certificates). Our p ≥ 10 results would matter only if his written `01` proof failed.
`01` is 73 lines but cites earlier work.

## Q3. How his order-9 proof works, and sizes

**Verified.**
- Structure (`lean/ERK-ORDER-NINE-PHYSICAL-CHART.md`, `ERK-NINE-COMPACT-PRIME.md`, `ERK-ORDER-NINE-ORDERED.md`,
  `ERK-NINE-ONE-OFF.md`, `ERK-NINE-EXACT-H48.md`, `README-REVIEWED-ORDER9-EXPLICIT-THIRTEEN.md`):
  1. Uniform floor (inequality (1)) and rank profile of a hypothetical 12-stage tableau.
  2. Off/clean census: in the end only "exactly one off-defect node" or "five off-defect and six clean nodes"
     remain (ordered fields).
  3. Five-off/six-clean: a Jacobi (Lobatto) pencil, a degree-8 scalar K8, and a degree-48 eliminant H48. It is
     closed by modular "good prime" arithmetic: primes 523 (`proof-dependencies/pass0345_rk9.md`) and 1319, with
     Lean "compact tapes" checked by kernel reduction.
  4. One-off branch: amplitude cases, a physical tail, and cubic/quartic "beta pencil" exits, with a small
     integral certificate (constant 631060).
  Ordering is used in the census, in the six-clean pencil and in "terminal positivity". Several leaves hold in
  any characteristic-0 field (e.g. `order9_no_five_off_five_on`, `order9_no_seven_off`, the one-off forward chart).
- The written proof is the manuscript `Runge_Kutta_Shorter_Proofs_and_Stronger_Bounds.txt`, which is **not in the
  repository** (only cited). The one-off branch alone is its lines 1773-2633 (`ERK-NINE-ONE-OFF.md`).
- Lean size (my measurement: transitive local imports, not counting Mathlib; read-only Python on the clone):
  - `RKCert.ERKOrderNineOrderedComplete`: 256 modules, 38,801 lines, 1.83 MB.
  - `RKCert.ReviewedNative.OrderNineExplicitThirteen`: 322 modules, 48,861 lines, 2.29 MB.
  - Both include shared infrastructure, e.g. the order-8 charts. About 52-55 modules with certificate-like names
    (Tape, Packet, Compact, GoodPrime, Finite, H48, Residue) make up ~9.5k lines / 0.46 MB. The two largest
    are `ERKOrderNineCompactTape6/7.lean`, 84-86 KB each.

**Ours (verified, our files).**
- Written proof: `cgpt/right-cut-proof{,-A,-B}.md` (369 lines, 25 KB) for (A'), (A), (B). NOTES Secs. 8, 10-13
  (about 250 lines, with checks). `HAND.md` (165 lines). The 4-page `explainers/lowerbound.tex`. Independent
  checks: `CHECK_*.md` (5 files, 1090 lines).
- Computation: 12 lex Gröbner eliminations over Q[y,x,ν] with ν = m symbolic. In sympy they take about 66 s in all
  (`analysis/proof/pa2/symA_results.txt`; the largest 61 s). Two independent implementations
  (`pa2/symA.py`, `check/check_A_sym.py`, about 30-70 lines each plus generators). The output is 12 eliminant
  polynomials in ν (largest degree 18). There are no stored certificates and no modular arithmetic in the final proof.
- External input: Butcher 1985 (BIT 25, 521-540; 20 pages; not reproved, not formalized) and Butcher 1965.
- Lean: `lean/RKBound`, 525 lines over ℝ. It proves the main theorem from the hypotheses `Butcher1985`,
  `StatementA` and `StatementB`, which are not formalized.

**Comparison (inferred).** Ours is much shorter: a few pages plus a one-minute symbolic computation, against a
manuscript of more than 2600 lines plus ~40-50k Lean lines. But ours is not machine-checked and rests on Butcher 1985.
His is (claimed) end-to-end Lean over ordered fields, including his own order-8 proof.

## Q4. Techniques

**Verified overlaps.**
- Peeling with (1-t)^n weights: `01`, "Actual L=b^TA^m is exact on the Beta functional". The `07` word identity
  ℓ_m(JP) = ℓ_{m+1}(P) is our Lemma 1.
- Left/right duality: forward spaces E_g, F_g (right words with their "exact polynomial") against reverse rows V_j
  seeded by h_1 = (m+1)LA - LY = (m+1)δ^T. Annihilation of E_q by V_j gives the rank count, inequality (1). This is
  the same principle as our Lemma Rank and the left/right cut. The identity "XJ-JX=J^2" (`06`, `07`) is our tJ - Jt = J².
- Plateau / nilpotent A·Y^† arguments ("A row plateau would contain βY", `07`) resemble our orbit lemma. Clock-local
  rows and Vandermonde arguments resemble the support step of Lemma W. The statements are not identical.
- c_s = 1 and D(1) at the boundary: FourTap (see Q1).
- Gram/moment determinants with weights X(1-X)^m resemble our Gauss-node and quadrature steps.

**Ours, not found in his files** (grep, plus reading of the files cited):
- Restriction to spine trees, and statements about Sp_n.
- Use of Butcher 1985. He writes "Only the publication/abstract was available for this pass, not the original
  argument" (`lean/ERK-LOW8-9.md`). No hits for Butcher's cubic 17ν³-5ν²-680ν-1600, our 17ν³-56ν²-619ν-942, or the 1019-cubic.
- The specific cut lemmas: moment classification of 5- and 6-stage blocks, h ∈ {t², t³, t(t-x)(t-x/2)}, the
  2:1 Gauss-node resultant, the two-adjacent-monomial step of (B), and the (A) overlap argument at stages 6-7 with
  symbolic-weight elimination.

**His, absent from ours.** The off/clean census by the quadratic defect, Hadamard products of defects, modular
"good prime" certificates, transfer to all rings through maximal ideals, real-closed-field transfer, and a full
Lean formalization.

## Q5. Other results of ours

- **Exact (11,18) method** (FINDINGS 30): superseded as a bound by his exact 17-stage real-algebraic order-11
  method (`research/erk11-seventeen-double-real/README.md`, Lean-certified per `palomar/erk11`). Our coefficient
  field (Lobatto-7, degree 8) and design differ. I have no evidence he has an 18-stage method in that field, but this has little value.
- **Split-pair mechanism**: his 17-stage witness has "A strict repeated clock carrying two different errors" with
  weights split as (B_m(u) ∓ g_m/s)/2. That is essentially the same idea (inferred).
- **c_s = 1 at minimal stage counts** (FINDINGS 5, 18; numerical): he proves c_s = 1 only inside hypothetical
  extremal tableaux (FourTap; `06` equality case; `order8_ten_stage_chart` "the actual final abscissa is 1").
  I found no observation about actual minimal methods. It is a numerical observation, of small weight.
- **Linear non-autonomous interpretation** (FINDINGS 3, 14, unverified): if spine conditions are exactly the order
  conditions for y' = M(t)y, our result says that for p ≥ 9 order p on linear non-autonomous problems already needs
  p+4 stages. His files have no such statement. I did not search the literature for prior results on stage counts
  for linear time-dependent problems.
- **Fast evaluators**: built on Zhang's own instruction-table approach; engineering, not compared.
- **Numerical searches** (no (11,17) in screens, (9,12) negative searches): superseded or moot given the theorems.

## Bottom line

As far as these files show, what of ours is not in Zhang's work:
1. **Order 9 for the spine subsystem**: Sp_n(9,12) = ∅. His theorems use all rooted trees.
2. **s_min(9) = 13 over every characteristic-0 field.** His table lists 12, and his Lean theorem says it does not
   promote the unordered case. This holds only if our proof works over ℂ. Our notes claim it, but it depends on
   Butcher 1985 holding over ℂ, which another agent is checking. Over ℂ the conclusion extends to every
   characteristic-0 field, because the system has rational coefficients (Nullstellensatz).
3. **A much shorter proof** of s_min(9) ≥ 13: a few pages plus a 1-minute symbolic elimination, against his
   >2600-line manuscript and 40-50k Lean lines. It is not machine-checked and relies on Butcher 1985.
4. Minor: weighted (9,12) infeasibility for every n (he has m ≤ 2, all trees); the possible linear non-autonomous corollary.

Everything about p ≥ 10 is covered and, for p ≥ 11, exceeded by his written uniform bounds (not Lean, except p = 11),
provided those are correct. The exact (11,18) method and the split-pair idea are superseded or already present.
