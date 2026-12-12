# Check A of the review of D. K. Zhang's RKResearch archive: quotations and arguments

Date: 2026-12-11. Independent checker A (one AI agent), for the realization supervisor. Laptop only; each run under
about 1 minute (one exploratory run took 2 minutes and was then split). No coordination with checker B.

Checked: `realization/zhang_review/GENERAL.md`, `ERK.md`, `DIRK.md`. Source: the read-only clone
`external/RKResearch/` (commit a91c79dd9, 2026-12-11); archive paths below are relative to
`external/RKResearch/ai-generated/`. Dates of Zhang's files come from the public GitHub commit metadata
(`logs/github_dates.log`); these are the dates recorded in the commits, not push dates. Zhang agreed to any use of
the archive; this note summarizes and cites.

Labels: [Q] quoted (location given); [X] exact computation here; [N] numerical here; [P] argument checked here by
hand; [H] judgment.

Notation: p = order, s = stages, c = A1, C = diag(c), Y = I - C, g = Ac - c^2/2 (C(2) means g = 0). For explicit
methods, E_g, F_g, f_g = dim F_g are Zhang's rooted spaces (ERK.md notation); "aligned" = bA = bY, "full spread" =
F_6 = F_5 + C F_5, "one-spill" = dim(F_5 + C F_5) = 6 < f_6 = 7. For DIRK, e_j = dim span{Phi(t): grade <= j} (all
trees; Zhang), and E_k, F_k, d_k, type O/N are the linear-word spaces of `realization/dirk/lower/NOTES.md` ([D]).
P(p) = least number of processors for order p in p sequential steps (FINDINGS 169).

## Verdicts

| report | verdict |
|---|---|
| GENERAL.md | **holds with corrections** (one wrong [P] statement: the single-prime characteristic-transfer test of Section 1.3; smaller corrections 2-7 below) |
| ERK.md | **holds** (two minor corrections; its conclusion is strengthened by the extra checks of Section 2) |
| DIRK.md | **holds with corrections** (the e_7 = 15 argument is right but holds over the reals and must cite the right Zhang file; one wrong reading of FINDINGS 57) |

## 1. GENERAL.md

**1.1 Paid midpoint extrapolation [Q, confirmed].** `research/paid-midpoint-extrapolation/PAID-MIDPOINT-EXTRAPOLATION.md`
states: unsmoothed explicit midpoint with an Euler start, levels n_i = 2i (p = 2r) or 2i - 1 (p = 2r - 1), Lagrange
weights in z = 1/n^2, an explicit RK tableau over Z[1/p!] of exact order p with 1 + floor(p^2/4) stages (r^2 + 1 or
r(r-1) + 1), cleared defect -1 at the tall tree of order p+1. The folder has exactly one commit, 63c1df748, dated
2026-11-26T05:42Z, so the present text is the text of that date. Two points GENERAL.md omits:
- The note itself says "No literature-priority claim is made" and cites Ketcheson and bin Waheed (2014) for the even
  sequence and Hairer-Norsett-Wanner, Section II.9, Theorem 9.3 (attributed to Gragg) for the odd-index expansion. Its
  proof is a formal-series version of that expansion (log of the doubled-system map S_h = M_h^2, odd in h). So "not
  via Gragg's asymptotic expansion" overstates the difference: it is a formal, all-tree proof of the same h^2
  structure.
- `ENDPOINT-ARCHITECTURE.md` (same commit): within affine combinations of unsmoothed endpoints, conditions
  E_0 + O_0 = 1, E_k = 0 (k <= floor((p-1)/2)), O_k = 0 (k <= floor(p/2)) are necessary and sufficient and the count
  is optimal. Confirmed as quoted.
- "No processor counts" [Q, confirmed]: the only occurrences of "processor" in the archive are in unrelated senses
  (near-identity "state processor", a "clock processor", conjugation by processors); there are depth (layer) results
  for DIRK/SDIRK but no width-per-layer or processor bounds.

**FINDINGS 204 update (credit to Zhang): accurate.** Its wording ("the odd-step construction as an explicit RK
method of exact order p with 1 + floor(p^2/4) stages, over Z[1/p!] ... first committed 2026-11-26 ... no processor
counts") matches the file and the commit metadata. Suggested additions [H]: (i) Zhang's note disclaims priority and
points to HNW II.9 and Ketcheson-bin Waheed, consistent with FINDINGS 204's own novelty paragraph; (ii) the
architecture lower bound of `research/erk-uniform-leapfrog/` (1.2 below), committed the same day (6937663b1,
2026-11-26T06:56Z), shows that (p^2+3)/4 is optimal among leapfrog-path methods and gives the corollary of 1.3.
The same holds for the added paragraph in `realization/parallel/extrap_picard/NOTES.md` (lines 188-192).

**1.2 Uniform leapfrog lower bound [Q, confirmed, with hypotheses to add].**
`research/erk-uniform-leapfrog/UNIFORM-LEAPFROG-WIDTH.md` (in Zhang's usage "width" = number of stages). Hypotheses,
in full: R a nonzero commutative ring with p! a unit; every path starts at the common origin Y_0 = y with an Euler
step Y_1 = y + H delta f(Y_0) and continues by Y_(j+2) = Y_j + 2 H delta f(Y_(j+1)), with its own mesh delta in R;
arbitrary signed weights on all derivative evaluations; paths of any lengths and parities; only identical evaluations
may share a stage. Claim: at least 1 + floor(p^2/4) stages; attained over Z[1/p!]; "an architecture theorem, not an
unrestricted ERK lower bound". GENERAL.md's summary is right but omits "p! a unit" and that each stage reads only
earlier stages of its own path (no cross-path dependencies). I did not check Zhang's proof line by line; I read the
census argument (Section 2 of the note) and found no gap. Numerical control [N] (`leapfrog_small.py`, all
configurations of path lengths with a path long enough for the tall tree, free meshes and weights, 10-20 starts):
p = 4 with 4 stages: best residual 2.5e-2 (none); p = 4 with 5: 6e-17 (paths of lengths 1, 3); p = 5 with 6: best
9.4e-3 (none); p = 5 with 7: 8e-17 (lengths 2, 4, the odd-step GBS). Consistent with the bound 5 and 7.

**1.3 Corollary P >= p/4 + 1 for leapfrog-path methods at p = 0 mod 4 [P, holds].** Line by line:
(i) convention: FINDINGS 169/179 count p sequential steps with the first step holding only the origin stage
(e.g. widths 1, 2, 3, ..., 3 at p = 9; 31 = 1 + 3*10 stages for odd-step GBS at p = 11), so s - 1 <= W(p - 1) is right
(a stage with a zero row is y itself, so the first step can hold only one useful stage); (ii) p = 4m: s - 1 >= 4m^2,
W >= 4m^2/(4m-1) > m, so W >= m + 1 = p/4 + 1; (iii) p = 4m+1, 4m+2, 4m+3: (m+1)(p-1) >= floor(p^2/4) in each case
(equality at 4m+3), so the count allows W = ceil(p/4). I also checked that the finer count (stages with path index
>= d must lie in steps d..p-1) gives nothing stronger, since the census numbers N_d decrease with d. Scope: the method
must lie entirely in Zhang's architecture (truncated GBS, FINDINGS 201, does). **Correction:** "P(12) = 3 (FINDINGS
207) needs a different structure" should read "P(12) <= 3, which FINDINGS 207 leaves undecided, would need a
different structure". Minor: in `realization/parallel/high_order/NOTES.md` (table near line 298) the 32-stage depth-12
build has layer width W = 4 (the "5 (4)" column is the GBS family), not "4 to 5".

**1.4 Moenius refinement [Q, confirmed].** `research/moenius-asymptotic-lower-refinement/README.md` (status "Written
mathematical proof, not yet formalized"; three commits 2026-12-07): lower triangular A, any nonzero commutative ring,
caterpillar conditions only, s >= 1 + sum_(j=0)^(p-2) G(min(j+1, p-j)), G(N) = min{g : (2g+3)(2g+1) >= N}, constant
sqrt(2)/6; s >= p^(3/2)/5 for p >= 141; 858 (863 explicit) at p = 256. Conditional: r = s - (number of distinct
abscissae) <= alpha p + o(p) gives (2 sqrt 2/3)[(1/2 - alpha)^(3/2) + alpha^(3/2)] for alpha <= 1/4, hence 1/3 for
r = o(p) (I checked alpha = 0 gives 1/3 and alpha = 1/4 gives sqrt(2)/6); continuous methods with pairwise distinct
nodes: sqrt(2)/3. All as quoted. I reran `realization/zhang_review/general/zh_moenius.py`: 858, 863 at p = 256; 203 at
p = 100; 2411 at p = 500 [X]. Ours: 351 at p = 100 (`figures/lower_bounds.txt`); the 3182 at p = 500 is the unchecked
extended count of `realization/constants_diag/NOTES.md` (the checked count there is 3002), as GENERAL.md says.

**1.5 Characteristic transfer [Q, confirmed]; the proposed single-prime test [P] is wrong as stated.**
`lower-bounds/CHARACTERISTIC-TRANSFER.md` says what GENERAL.md quotes (S, M = positive generator of ker(Z -> S),
exceptional primes = prime divisors of M, any integer elimination certificate is a multiple of M). The sentence "so
'empty modulo q' ... is evidence" is GENERAL.md's inference, not Zhang's ([H]; it is reasonable, since a nonempty
characteristic-0 system has solutions modulo all but finitely many primes).

The valuation packets are paraphrased too strongly. `research/valuation-prime-place-native/` (Lean theorem
`no_solution_of_prime_place`) only moves a characteristic-0 solution into an algebraically closed valued field with
residue characteristic q, with the guards still nonzero **in that field**; the obstruction must be proved there.
"A putative solution reduces to a solution modulo that prime, with the guards still nonzero" is not in Zhang: a guard
g(x) != 0 can reduce to 0. `valuation-projective-tangent-native/` concerns vectors in the maximal ideal and the
lowest-degree homogeneous parts; the top-degree version for non-integral solutions follows by the same scaling [P].

**Counterexample to the test of GENERAL.md 1.3** [X, `transfer_counterexample.py`]: f = x^2 - 7x with guard x != 0.
(a) Modulo 7, f = x^2 forces x = 0, which the guard excludes: the guarded system is empty over the algebraic closure
of F_7. (b) The top-degree part x^2 has no nonzero zero. Yet x = 7 is a solution over Q. The test is valid only if (a)
is emptiness of the system **without** the inequation guards (or with guards shown to stay units at the place).
The suggested repair "add the guards as equations z g - 1" cannot work in this form: for nonconstant g the top-degree
part of z g - 1 is z g_top(x), and (x, z) = (0, 1) is a common zero of all top-degree parts, so (b) always fails (the
same holds for positive weights). The project's [C0-p] argument (`realization/one_more/order14_proof6/NOTES.md`,
Section 3) is different in the decisive point: all unknowns are points of projective spaces and the nonvanishing
conditions are encoded by the projective structure, so they survive reduction. **Do not use the test of GENERAL.md
1.3 on the RKN systems (FINDINGS 202, 209) as stated.**

**1.6 Dense output s >= 2m - 1 [Q, confirmed] and dates.** `research/erk-dense-width/README.md`: an explicit tableau
with an exact dense derivative decoder through tree size m >= 6 needs s >= 2m - 1, over fields with 5! a unit for the
size-six step and, for general m, over rings with (m-1)! a unit and a decoder linear over the ring; 11 attained at
m = 6. GENERAL.md's "over fields with 5! nonzero" should say "(m-1)! a unit" for general m. One commit, 10c21eac0,
2026-11-26T13:44Z. Ours: FINDINGS 45(a) ("Continuous explicit methods of order p >= 6 need at least 2p-1 stages,
already for y' = M(t)y"), first in commit ad13eaf (`realization/connections/CONNECTIONS.md`, 2026-12-07 07:43 +0300)
and in FINDINGS.md in commit 3423ec3 (2026-12-07). **Zhang's is 11 days earlier.** The statements differ in scope
[H]: ours uses only the linear (caterpillar) conditions (methods for y' = M(t)y), over fields of characteristic 0;
Zhang's uses all rooted trees (FINDINGS 43 notes that `erk-dense-width/*` uses componentwise products) and holds over
rings. For full continuous methods the number 2p - 1 is Zhang's first; FINDINGS 45(a) should cite it.

**1.7 Other [Q] items of GENERAL.md spot-checked, all confirmed:** Zhang's characteristic-0 ERK and DIRK columns
(`lower-bounds/README.md`: ERK 12, 14, 17, 18, 20, 21, 23, 25, 27 at p = 9..17; DIRK 15, 18, 19, 21, 22, 24, 25, 27, 29
at p = 12..20); `research/dirk-depth-over-rings/` (ceil(p/2) layers, R = AC - CA on dependency edges);
`research/strict-sdirk-depth-over-rings/`, `research/sdirk-nine-stable-depth/` (11 layers);
`research/erk8-universal-native-floor/` (11 stages over every nontrivial ring with 8! a unit, Lean).

## 2. ERK.md

- [Q, confirmed] `CURRENT.md`, December 11 update: "The unrestricted interval remains **19–20**" for real ERK12.
  "Other 19-stage cases are still open." is at line 42, in the section "Active real stage-count gaps (December 4,
  2026)", not in the December 11 update (a second, similar sentence "Other 19-stage cases remain open." is at line 46).
  ERK.md cites "CURRENT.md" without a section: fine, but the date is December 4.
- [Q, confirmed] Exclusion hypotheses. Every exclusion ERK.md names assumes at least one property our tableaux lack:
  `erk12-nineteen-nonneutral-four-three-complete` and `-protected-two-three-complete`: full spread and dim L_4 = 4
  (ours: one-spill, dim L_4 = 3); quiet/nonquiet complementary: full spread, q = 4 and a fixed clock c_18 at a root of
  D (the roots 0.0849, 0.2656, 0.5, 0.7344, 0.9151 are right [N]); the one-spill results listed
  (`five-seven-dense-unit-prefix`, `-nonunit-first-complete`, `-unit-free-local-products`, `-invariant-second-complete`,
  `-noninvariant-eigenline-outside-terminal`, `five-pure-distinct-active-reduction`): all assume l = bA - bY != 0;
  the three aligned (5,7) notes say they do not treat one-spill (five-head-noncore line 426, maximal-double-head line
  15, terminal-alias-ranks Section 3 assumes full spread and dim L_4 = 4).
- **Extra check.** 255 of the 944 `erk12-nineteen-*` READMEs contain "F_6=F_5+CF_5"; 22 mention one-spill. I read the
  result statements of all 22: besides those above, `five-pure-cyclic-fold`, `-cyclic-repeat-ingress`,
  `-distinct-active-exit`, `five-seven-full-spread-unit-inertia`, `-noninvariant-eigenline-terminal-unit`,
  `-two-label-maximal-living` assume nonalignment; `five-pure-head-graph`, `five-head-three-adjoint-protected-solitary-complete`
  assume full spread; `folded-high-pure` and `large-raw-ingress` are about f_6 = 8; `high-pure-rank`,
  `aligned-five-seven-unprotected`, `aligned-five-seven-terminal-alias-ranks` give necessary conditions that ours meet.
  The one exclusion ERK.md does not mention, `erk12-nineteen-five-pure-localized-spill` (one-spill, (5,7)), needs a
  single-clock eta in F_6 outside F_5 + C F_5. **[N] Our `search/solutions/s19_p12_realization_small.txt` has none:** every single-clock part of F_6
  lies in F_5 + C F_5 (`singleclock.py`, 80 digits, tolerance 1e-40, `logs/singleclock_small.log`); I also reproduced
  dim(F_5 + C F_5) = 6 < f_6 = 7 and dim V_6 = 0 with ERK.md's `pure.py`. So no exclusion among the 277 notes that
  mention a spread hypothesis covers our tableau; about 667 notes that mention neither were not read (as ERK.md says).
- The theorem "a literal coordinate three-plane F_4 is impossible" (`five-pure-distinct-active-reduction`, Section 3)
  is stated "without a backward or active-chart hypothesis", so applying it to our aligned tableaux is right.
- Verdict: **holds**. ERK.md's conclusion (no contradiction; our 19-stage order-12 tableaux lie in the aligned,
  protected, one-spill (5,7) branch that Zhang has not excluded) is supported, with the scope "among the notes read".

## 3. DIRK.md

**3.1 Quotations [Q].**
- (i) C(2) implies a literal zero first row: `research/dirk14-width-twenty-original-terminal-rank-ingress/README.md`,
  Section 3: "If C(2) holds, the literal first row is zero". Confirmed (trivially g_1 = a_11^2/2).
- (ii) `research/dirk14-width-twenty-unmarked-full-eleven-quadratic-support-three/README.md`, Section 1: confirmed,
  but its scope is the window (e_6, e_7, e_11) = (13, 14, 20). The step "delta = 1 (L_7(c) in F_7) forces a nonzero
  first row, so c_1 = a_11 != 0" is general; "b_1 = 0" is specific to that window. DIRK.md's "if L_7(c) is pure ...
  then c_1 = a_11 != 0 and b_1 = 0" should attach b_1 = 0 to the (13,14,20) window.
- (iii) `research/dirk12-fifteen-frame/README.md`: "This latter equality cannot have any literal zero row" (for
  g != 0, ranks (f_3..f_6) = (2,3,4,6)). Confirmed.
- (iv) `lower-bounds/first-zero-corank-one-floor.md`: s >= 1 + Q(p-1) when the first diagonal entry is zero and
  rank([C,A] - A^2) = s - 1, which is automatic if the first diagonal entry is the only zero. Confirmed.
- **e_7 <= 15 at order 14 with 20 stages.** The table of `dirk14-width-twenty-original-terminal-rank-ingress`
  (Section 2) gives e_7 <= 15 only in the cases D_2 != 0, and Section 3 lists e_7 = 14, 15, 16 as possible; the cap is
  in `research/dirk14-width-twenty-terminal-one-cubic-normalization/README.md`, line 3: "For any real 20-stage
  ordinary lower triangular method of order 14 with b_s != 0, the genuine ordinary rank e_7 is at most fifteen"
  (e_7 = 16 with c_s = 1 would give dim M_6 = 4). So the cap holds **over the reals, for b_s != 0**. e_6 <= 14 is in
  terminal-rank-ingress, Section 2 (real).
- Zhang's real 13-stage order-11 DIRK (`research/dirk11-thirteen-k3-short-flag/REAL-ORDER11.md`, "a real ordinary
  DIRK method of order eleven in 13 stages", exact arithmetic over a degree-4320 field): confirmed; commits
  2026-11-29. Zhang's own `upper-bounds/README.md` still lists 14 at order 11 and 12 at order 10 (the inconsistency
  DIRK.md notes).

**3.2 "Every 20-stage order-14 DIRK has e_7 = 15" [P*, holds over the reals with the corrected citation].**
- Minimality: 20 is our lower bound ([D] Theorem 11, FINDINGS 58), so a 20-stage method has the fewest stages and
  [D] Lemma 1 holds (it is used in Lemma 4(a) and hence in Lemma E). b_s != 0 is automatic: otherwise delete the last
  stage and get 19 stages.
- Both ends are of type O: `realization/dirk/order18_30/NOTES.md`, Section A, table: an end of type N needs 22 at
  p = 14 [P given the counts there].
- Type O at the start: [D] Lemma 3(a) (type O and 2k <= p; k = 7, p = 14) gives dim E_7(linear) = 8 + d_7; Lemma E
  (p >= 12, k = 7 <= floor(p/2)) gives d_7 >= 7; so dim E_7(linear) >= 15. These dimensions are invariant under the
  change of basis of Lemma 2 (a similarity commuting with C), and in the original basis E_7(linear) is contained in
  Zhang's E_7 (caterpillar trees are trees, eta = 1), so e_7 >= 15. With Zhang's real cap, e_7 = 15. Correct.
- The side remark "also directly d_6 >= 7 by lower2 Theorem 2, giving e_6 >= 14" for type N: Theorem 2 (d_k >= 2k-5,
  k >= 6) and Lemma 3(a) with 2*6 <= 13 do give e_6 >= 14; to reach e_7 >= 15 one also needs Zhang's strict growth
  E_6 < E_7 (terminal-rank-ingress, Section 2). Not needed, since the count already excludes type N.
- **Corrections:** state it as "every real 20-stage DIRK of order 14 has e_7 = 15" and cite
  `dirk14-width-twenty-terminal-one-cubic-normalization` for the cap. The consequence (Zhang's windows (13,14,*) and
  (12,14,*) are empty) then holds over the reals, which is Zhang's setting.

**3.3 C(2) dichotomy for `order18_30` Proposition 1(b) [P*, holds].** With c = A1 and eta = 1: A eta = C eta,
A^2 eta = A C eta, C A eta = C^2 eta, so F_2 = span(A C eta - C^2 eta/2) = span(g), d_2 = 1 iff C(2) fails (a
similarity commuting with C maps g to T g, so this is basis independent). Non-C(2): d_2 = 1, Lemma 4(d) gives
d_3 >= 2, Lemma 4(d) at k = 3, 4, 5 with Lemma D(ii) (not all three by one) gives d_6 >= d_3 + 4 >= 6. Proposition
1(b) gives d_6 in {5, 6}. Hence d_6 = 5 forces d_3 = 1, so d_2 = 0 (Lemma 4(d) would otherwise give d_3 >= 2), i.e.
C(2); and non-C(2) forces d_6 = 6. Correct, for linear problems, every field of characteristic 0.

**3.4 Caveat "an origin row need not be a literal zero row" [X, holds].** `origin_row.py`: rows (1/3, 0, 0),
(1, -1, 0), 2(1, -1, 0); c = (1/3, 0, 0); u = e_3 - 2 e_2 has uA = 0, uC = 0; no row of A is zero. The change of basis
T of [D] Lemma 2 (row 3 replaced by u) commutes with C and makes row 3 of TAT^(-1) zero, but turns eta = 1 into
T1 = (1, 1, -1); a linear word weight is preserved, while the weight of the tree [[.],[.]] changes (-323/2835 against
-113/2835). So the change of basis preserves only the conditions for linear problems, as DIRK.md says.

**3.5 FINDINGS 57's last sentence.** It needs rewording (right), but DIRK.md's guess at its meaning is not right: the
sentence was written (2026-12-08) about the methods built in `realization/dirk/upper/NOTES.md` (Section 5 SDIRK
methods and the "Nonlinear DIRK methods" built with Lemma 2' and Theorem E, line 136; general lower triangular second
block), not about constructions with all diagonal entries nonzero. Suggested wording [H]: "The nonlinear SDIRK and
DIRK methods constructed in `realization/dirk/upper/` have more stages than Zhang's; the later DIRK methods of
FINDINGS 70-125 have fewer at orders 14-20."

## 4. Wording fixes on our side (task item 3)

| place | proposed fix | right? |
|---|---|---|
| `realization/dirk/lower/NOTES.md` line 97 ("at p = 11 the best method has 14") | Zhang has a real 13-stage order-11 method, so 13 (= Theorem 10) is the minimum | **right**. The 13-stage method was committed 2026-11-29, before line 97 was written (2026-12-08); line 97 follows Zhang's own upper-bound table, which still says 14. Cite `research/dirk11-thirteen-k3-short-flag/REAL-ORDER11.md` (degree-4320 real algebraic field, exact) |
| FINDINGS 57, last sentence | reword | **right that it needs rewording; the stated reading is wrong** (3.5) |
| FINDINGS 44 ("order 8 with 10 stages") | say "weighted order 8 (functionals <(1-t)^m f>/m!, m = 2, 3, 4)" | **right**: `realization/checks/order12/CHECK_ORDER12.md` Section 5.7 (line 183) says these finite-field data have index m = 2, 3, 4 and that for ordinary tableaux none exists over F_P with P > 8; Zhang's Lean theorem (11 stages over every ring with 8! a unit) agrees |
| `realization/dirk/order18_30/NOTES.md`, Section A, last remark ("after reordering is c_1 = 0") | "after the change of basis of [D], Lemma 2" | **right** (3.4); the statement in the same section "proved for p in {6, 8, ..., 16} ... (after the change of basis of Lemma 2)" is already correctly qualified |

## 5. Numbered corrections

1. GENERAL 1.3 (characteristic transfer): the single-prime test is false as stated (counterexample in 1.5 above);
   condition (a) must be emptiness without the inequation guards, or the guards must be shown to remain units; the
   "z g - 1" repair always breaks (b). Also remove "with the guards still nonzero" from the paraphrase of Zhang's
   valuation packets.
2. GENERAL 1.1: "P(12) = 3 (FINDINGS 207)" -> "P(12) <= 3, which is undecided (FINDINGS 207)".
3. GENERAL 1.1: list all hypotheses of the leapfrog theorem (p! a unit; Euler start from the common origin; each
   path reads only its own earlier stages; only identical evaluations shared).
4. GENERAL 1.1: Zhang's note makes no priority claim and cites HNW II.9 Thm 9.3 and Ketcheson-bin Waheed; its proof
   is a formal version of the h^2 expansion, not an argument independent of it.
5. GENERAL 1.5: Zhang's dense bound (2026-11-26) precedes FINDINGS 45(a) (2026-12-07); cite it there; for general m
   the hypothesis is (m-1)! a unit, not 5!.
6. GENERAL 1.1: the 32-stage depth-12 pipeline build has W = 4 (not "4 to 5").
7. ERK.md: "Other 19-stage cases are still open" is from the December 4 section of `CURRENT.md` (line 42).
8. DIRK 3.2: the cap e_7 <= 15 is in `dirk14-width-twenty-terminal-one-cubic-normalization` (real, b_s != 0);
   `-original-terminal-rank-ingress` alone allows e_7 = 16 when D_2 = 0. The conclusion "e_7 = 15" is over the reals.
9. DIRK 3.1 (ii): b_1 = 0 belongs to the (13,14,20) window; c_1 = a_11 != 0 follows from delta = 1 alone.
10. DIRK 3.5: FINDINGS 57's last sentence refers to the methods of `realization/dirk/upper/`, not to methods with
    nonzero diagonal.

## 6. Safe to cite in FINDINGS [H]

- Zhang's odd-step construction and its date (already in FINDINGS 204, accurate), plus the leapfrog architecture
  bound 1 + floor(p^2/4) (`research/erk-uniform-leapfrog/`, 2026-11-26) with its hypotheses, and the corollary
  "leapfrog-path methods need at least p/4 + 1 processors at depth p when p = 0 mod 4" [P given Zhang's theorem,
  which is a written proof, not checked here beyond reading and the p = 4, 5 numerical control].
- Zhang's dense bound s >= 2m - 1 (2026-11-26) as prior to FINDINGS 45(a), with the difference in scope.
- Zhang's refined lower constant sqrt(2)/6 over rings and for DIRK, and the conditional 1/3 for o(p) repeated nodes
  (2026-12-07, written proof, not checked).
- ERK: no contradiction at order 12; our tableaux are aligned, protected, one-spill (5,7) and outside every exclusion
  read (277 notes with a spread hypothesis) [Q + N].
- DIRK: every real 20-stage DIRK of order 14 has e_7 = 15 [P given [D] Lemmas 1, 3(a), E, the type-N count of
  `order18_30` Section A, and Zhang's real cap] -- with correction 8. The C(2) dichotomy (3.3). The origin-row caveat.
- Not safe: the single-prime characteristic-transfer test of GENERAL.md 1.3.

## 7. Files and reproduction (from this folder)

- `singleclock.py FILE 19` (single-clock parts of F_6; uses `../../zhang_review/erk_scripts/pure.py`), log
  `logs/singleclock_small.log` (7 s).
- `leapfrog_small.py p s [starts]`, logs `logs/leapfrog_p4_s4.log`, `leapfrog_p5_s6.log`, `leapfrog_p5_s7.log`,
  `leapfrog_small.log` (the first, longer run).
- `origin_row.py`, log `logs/origin_row.log` (sympy, exact).
- `transfer_counterexample.py`, log `logs/transfer_counterexample.log`.
- `logs/github_dates.log`: commit metadata of Zhang's folders (GitHub API) and of our first statements of the
  continuous-methods bound (git log).
- Rerun of `realization/zhang_review/general/zh_moenius.py` (output in 1.4).
