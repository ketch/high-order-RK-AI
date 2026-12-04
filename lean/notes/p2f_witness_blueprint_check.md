# Independent check of `lean/notes/p2f_witness_blueprint.md` (Phase II, part f)

Checker p2f-check, 2026-12-04. Brief: `lean/notes/phase2_brief.md`. My own scripts and logs:
`lean/scripts/check_p2f_tower.py` (+ `.log`; written from scratch, does not import `verify_moenius13.py`
or any `p2f_*` script) and `lean/scripts/check_p2f_lean.log` (Lean reruns on the workstation).
Notation: t = c₃, y = c₁₂, F ∈ ℤ[t] of degree 8, y² = P₁(t) y + P₀(t), D = P₁² + 4P₀,
R = ℚ[t,y]/(F, y² − P₁y − P₀); (t₀, y₀) is a real point of R; T0–T4 are the certificate checks of
blueprint Section 4.3.

**Verdict: pass with fixes.** The data, the real points, the soundness argument and the feasibility
measurements all check out. The fixes are small: one wrong number (F₈), one stale line number, and two
points the production generator must make explicit (densities of the `atvD` tables; T0 and T2 for n ≤ 6
not yet run).

## 1. Tower description (from the JSON directly)

Coefficient lists in `tower` are ascending (checked: row sums give c₃ = t exactly). All verified by
`check_p2f_tower.py`:

| claim | result |
|---|---|
| deg F = 8, integer coefficients, up to 72 digits | yes (72 digits); F squarefree and irreducible over ℚ |
| leading coefficient F₈ ≈ 4.9·10⁶⁷ | **no: F₈ ≈ 4.909·10⁷⁰ (71 digits).** Fix the number (it is positive, which is all that is used) |
| P₀, P₁ of degree ≤ 7, numerators up to 174 digits, denominators up to 164 | yes (deg 7 both; P₀ 173/164, P₁ 174/164 digits) |
| 14 fixed coordinates: 12 zeros (a_{i,2}, i = 5..8, 10..13; b₂, b₃, b₄, b₉), a₂,₁ = 5/4, a₁₃,₉ = −4 | yes |
| 77 others of the form u(t) + v(t) y, deg u, v ≤ 7; 31 with v = 0 | yes (fixed ∪ free = all 91 coordinates, disjoint) |
| 70 of 78 entries of A and 9 of 13 weights nonzero | yes |
| t = c₃, y = c₁₂ | yes: Σⱼ a₃ⱼ = t exactly, and Σⱼ a₁₂,ⱼ reduces in R to exactly y |

## 2. Real points

* F has exactly **8 real roots** (sympy exact isolation over ℚ, then exact bisection to width 2⁻⁸⁰ and
  2⁻³²⁰ with integer arithmetic). Roots ≈ 0.188999900580, 0.189202711487, 0.190057201428,
  0.191146744921, 0.875812527728, 0.876959382655, 0.881841281325, 0.888185636100: all in [0, 1], matching
  `p2f_realroot.log`.
* D(t₀) ≈ 0.3487 or 0.0692 at the roots (alternating), so D > 0 at every root. The termwise rational lower
  bound of D (the `termLB` of blueprint 4.4, needs lo ≥ 0) on my 2⁻⁸⁰ intervals is positive for all 8
  roots (≥ 0.067). The blueprint's coarser intervals give 0.017–0.149 (`p2f_realroot.log`); also positive.
* Order conditions: I generated the 486 nonplanar rooted trees of order ≤ 9 myself (counts 1, 1, 2, 4, 9,
  20, 48, 115, 286) and evaluated b^T Φ(t) − 1/γ(t) with mpmath at 120 digits at **all 16 real points**
  (8 roots × 2 roots y₀ of the quadratic). Max residual over the 486 trees: 2·10⁻⁹⁵ to 8·10⁻⁹² at every
  point (t₀ is accurate to about 10⁻⁹⁶). The bushy order-10 condition fails (residual −2.4·10⁻⁶ to
  −7.9·10⁻⁶). Control: a₁₃,₁₂ + 10⁻³⁰ gives residual 1.1·10⁻³¹. So all 8 real roots (16 real points)
  work, as claimed.
* Distinct (Φ, γ) per order at one real point (numerical, 60-digit keys): 1, 1, 2, 4, 9, 20, 48, 114,
  280 (sum through order 8: 199), and no Φ occurs with two different densities. Matches the blueprint's
  table and the table sizes (199 + 199 vectors), from which the check counts follow: T2 = 312 (188 at
  n = 7), T4 = 476 (I recomputed both from the sizes).
* Remark (not an error): only four distinct values of y₀ occur over the 16 points, and D(t₀) takes two
  values; the eight roots of F pair up into Galois-related groups. This doesn't affect the route.

## 3. Soundness of the proposed route

I read `RKBound/Order.lean` (`RTree.node : List RTree → RTree`, mutual `order/orderL`, `gamma/gammaL`,
`ew/ewL`; `HasOrder a b s p := ∀ t, t.order ≤ p → dot s b (ew a t) = 1 / t.gamma`), `RKBound/Defs.lean`
(`mulA a v i = Σ_{j<i} a i j * v j`, `dot s b v = Σ_{i<s} b i * v i`) and the arithmetic actually used in
the generated Lean (`P2fCertRing` template in `p2f_gen_certs.py`).

* **Evaluation is a homomorphism.** `evalQ`/`ev` of `padd`, `pscale`, `pmul` are exact identities with no
  hypothesis. `stepD c rest negFmD` with `negFmD = [−F₇/F₈, …, −F₀/F₈]` replaces the leading term
  c·t^m (m = |rest| ≥ 8) by c·t^{m−8}·Σⱼ(−Fⱼ/F₈)tʲ, which equals c·t^m exactly when F(t₀) = 0. `redD` is
  only called with k = len − 8 steps, so `rest` always has ≥ 8 entries and the truncating branch
  `stepD _ [] (_ :: _) = []` is never reached; the blueprint's `length_stepD` hypothesis covers this.
  `mul` has three branches (a factor `isZero`; `isZ x.2 ∨ isZ y.2`, where the y² term vanishes because
  that v evaluates to 0; general, where v₁v₂y² is replaced by v₁v₂(P₁y + P₀)). Each is correct under
  `hmon` and `hy`. Sound.
* **Checks imply the real conditions.** `isZ`/`isZero`/`List.contains`/`==` on lists of `ℚ` are
  `BEq` from `DecidableEq` (lawful), so a `true` result gives equality of rationals and hence of
  evaluations; syntactic equality in T1/T2 is a sufficient (stronger) condition, so a non-canonical
  normal form could only make a check fail, never make it unsound. `resOK` gives Σ ev(bᵢ)ev(vᵢ) − 1/g = 0
  in K (needs (g : K) ≠ 0: γ > 0 and char 0). `ofI` divides by a natural d; whatever ℚ value results is
  by definition the tableau, so no soundness obligation there. The homomorphism uses only F(t₀) = 0,
  F₈ ≠ 0 and the quadratic relation; R need not be a field. Agreed.
* **Coverage by structural induction, no permutation lemma.** Checked against the Lean definitions:
  for `ts = t₁ :: rest` with k = order t₁ (1 ≤ k ≤ n), `ewL (t₁ :: rest) i = mulA a (ew a t₁) i ·
  ewL a rest i` and `gammaL (t₁ :: rest) = gamma t₁ · gammaL rest` with `gamma t₁ = k · gammaL ts'`
  (ts' the children of t₁, orderL ts' = k − 1). Strong induction on n = orderL ts applies to ts'
  (order k − 1 < n) and rest (order n − k < n); T1 supplies (AΦ, k·g), T2 closes the product in
  `fvD n`. Since every *ordered* list is handled by peeling its head, the order of siblings never matters
  and no commutativity of the Hadamard product is used. Order ≤ 8 trees: `cover_forest` on the children
  (orderL ≤ 7) and T3 with density order·e.2 = `gamma`. Order-9 trees: children nonempty (orderL = 8),
  head t₁ of order k ∈ 1..8 covered via `cover_tree` + T1 (needs `atvD 8`), rest of order 8 − k ≤ 7 via
  `cover_forest`, then T4. `dot 13` reads only i < 13, and all tables have length 13. The argument is
  correct.
* **Count 2056.** Enumerating `List RTree` by `orderL` gives 1, 1, 2, 5, 14, 42, 132, 429, 1430 `RTree`
  values of orders 1..9 (Catalan(n − 1)), total 2056. Confirmed.
* **Gap to close in the production generator (fix).** In the prototype, T1 (`matvec Arows (ofV fv) ==
  ofV atv`) checks only vectors, and the densities of `atvD` entries appear in T2/T4 as Python-computed
  literals (`{atv[k][ia][1]} * fvg_…`). The blueprint's specification of T1 ("second components are
  k * (fvD (k−1))[j].2") is right, but the production files must either define the second component of
  `atvD k` syntactically as `k * fvg_{k−1}_j` or check it; otherwise `cover_forest` has no link between
  the literal and `gamma`.
* Still to run in production: T0 and T2 for n ≤ 6 (124 checks), as the blueprint says.
* `decide +kernel` adds no axiom beyond the kernel's own GMP-accelerated `Nat` operations (no
  `Lean.ofReduceBool`); the blueprint's plan to confirm this with `#print axioms` is right.

## 4. Feasibility (Lean reruns)

Own copy `~/rk_lean_chk2f` (`mk_lean_copy.sh`), CPUs 32-36, `ulimit -v 134217728`, `nohup setsid`; PIDs
recorded; copy and scratch directory deleted afterwards. I regenerated all files with
`p2f_gen_proto.py` and `p2f_gen_certs.py` from the repository; the 27 certificate files are byte-identical
(md5) to those in `~/p2f/certs`. Results (`lean/scripts/check_p2f_lean.log`):

| run | theorems | result | wall time | kernel time (sum / max) | peak RSS | blueprint's figure |
|---|---|---|---|---|---|---|
| build P2fCertRing + Data0..7 | — | ok | 91 s (Data7: 35 s) | — | 7.9 GB | 3–28 s per file |
| build P2fProtoData/Ring | — | ok | 16 s | — | 6.9 GB | — |
| `p2f_proto_check4d` (monolithic, order ≤ 4) | 1 | accepted | 111 s | — | 11.7 GB | 79.5 s, 10.2 GB |
| `p2f_proto_neg` (perturbed a₁₃,₁₂ must give `false`) | 1 | accepted | 13 s | — | 7.8 GB | 13.4 s |
| `p2f_cert_t4_3` (order 9, 119 pairs) | 119 | all accepted | 300 s | 295 s / 3.1 s | 7.4 GB | 321 s / 3.4 s |
| `p2f_cert_t1_8_0` (A·Φ at order 8, heaviest) | 38 | all accepted | 251 s | 247 s / 8.6 s | 8.3 GB | 265 s / 9.3 s |
| `p2f_cert_t3` (orders 1–8) | 199 | all accepted | 309 s | 304 s / 1.9 s | 7.2 GB | 325 s / 1.9 s |

The certificate timings reproduce the blueprint's within about 10%; check4d was 40% slower and used 15%
more memory than reported (other load on the machine, or variation; it is the rejected monolithic route
anyway). The estimate of about 55 CPU-minutes of kernel time and 8–9 GB per process for the split route
is consistent with these samples.

## 5. The proof.tex citation

`writeup/proof/proof.tex`, proof of `thm:main` (a), now **line 1164** (the blueprint says "around line
1158"; the working copy of proof.tex has uncommitted changes): "For p = 9, 13-stage methods exist
\cite{Khashin2009,Moenius2026}, so s_{min,ℝ}(9) = 13." Line 67 of the same file says Khashin "found one
numerically" and Moenius "gives one with exact real algebraic coefficients". So proof.tex itself
describes Khashin's method as numerical; a numerical solution of this overdetermined system does not by
itself prove that an exact solution exists, so the existence claim in the proof rests on Moenius's exact
method (verified exactly in this repository by `verify_moenius13.py`, and independently here at 16 real
points to 90+ digits, which supports but does not prove exactness). The blueprint's remark is correct and
its suggested rewording is reasonable. Caveat: I could not read Khashin (2009) (not in `literature/`;
S. I. Khashin, "A symbolic-numeric approach to the solution of the Butcher equations", Canad. Appl. Math.
Quart. 17(3), 2009), so I cannot say whether that paper gives any rigorous existence argument; reading it
would settle this but is not needed for the Lean route.

## 6. Minor remarks on the blueprint

1. Section 1: F₈ ≈ 4.9·10⁷⁰, not 10⁶⁷ (fix).
2. Section 6.1: line number 1164, not ~1158 (fix).
3. Section 3, item 4 ("an existence certificate needs the exact algebra anyway"): slightly too strong;
   one could certify a square subsystem by interval Newton and prove that it implies the rest, but that
   implication is itself algebra, so the conclusion (reject this route) stands.
4. Section 4.3 / prototype: the `atvD` density link (Section 3 above) must be made explicit (fix).

## Files

* `lean/scripts/check_p2f_tower.py`, `lean/scripts/check_p2f_tower.log` (parts 1–3; runs in 3 s locally)
* `lean/scripts/check_p2f_lean.log` (part 4)
* this file
