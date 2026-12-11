# Zhang's RKResearch archive: DIRK and SDIRK results compared with ours

Date: 2026-12-11. One AI agent, for the realization supervisor.
Checked twice (checks/zhang_review_a, checks/zhang_review_b); corrections applied 2026-12-11. Corrections are marked
A-n (item n of Section 5 of `realization/checks/zhang_review_a/CHECK.md`) or B-n (correction n of
`realization/checks/zhang_review_b/CHECK.md`).
Source: shallow clone of D. K. Zhang's `RKResearch` (commit a91c79dd9) at `external/RKResearch/` (read-only,
gitignored); below, `Z/` stands for `external/RKResearch/ai-generated/`. Zhang agreed to any use of RKResearch;
this note summarizes and cites paths.

Labels: [Q] quoted from Zhang's archive (path given); [X] exact computation here; [M] computation modulo a prime
here; [N] numerical here; [P*] a short argument of mine from our checked lemmas, checked once since (check A,
Sections 3.2-3.4, with the corrections marked A-8 below); [H] judgment.

Notation. Grade of a rooted tree = number of vertices minus 1. Stage-weight vector Phi(t): Phi(leaf) = 1,
Phi([t_1..t_m]) = prod_i A Phi(t_i) (componentwise product). e_j = dim span{Phi(t): grade <= j} (Zhang's "actual
numerical rank", all trees); f_j = dimension of its "pure" part (combinations whose exact polynomial is zero).
Our d_k, E_k, F_k, types O/N: `../dirk/lower/NOTES.md` (linear words only; type O = an "origin row" u != 0 with
uA = 0, uC = 0 exists at that end). g = Ac - c^2/2; C(2) means g = 0. D_1 = A^T b - (1-c) o b,
D_2 = A^T((1-c) o b) - (1-c)^2 o b/2 (o = componentwise product).

## 1. Question 1: do Zhang's record DIRK tableaux have c_1 = a_11 = 0?

**Yes, at every order where I could read a stored record tableau (orders 7, 10, 11, 12, 13, and also his
21-stage order-14 method): the first row of A is literally zero, so a_11 = c_1 = 0. In every case the last stage
also has a_ss = 0 and c_s = 1 where I read it.**

| order | Zhang's stages (record?) | file | first row | how read |
|---|---|---|---|---|
| 7 | 7 (minimum) | `Z/upper-bounds/rational/dirk_rational_seventh_order_endpoint_christoffel_seed_and_true_nonlinear_shared_pole_20261123.md` | c = (0, c1, ..., 1), "row 0" zero | [Q] |
| 10 | 11 (minimum over the reals) | `Z/research/causal-profile-reduction/dirk-order10-eleven-real-decimal.csv` | zero; c_11 = 1 | [X] read from file (stage 2 has c_2 = 2, zero weight) |
| 10 | 12, 13, 14 (rational / factorial-unit) | `Z/research/dirk10-*/tableau*.json` | zero | [X] read |
| 11 | 13 (minimum; real tableau over a degree-4320 field) | `Z/research/dirk11-thirteen-k3-short-flag/REAL-ORDER11.md`; literal mod 331 `Z/research/dirk11-thirteen-f331-k3/tableau.json` | zero ("origin coordinate") | [Q] real; [M] mod 331: all trees through order 11 hold, row 1 zero, a_13,13 = 0 |
| 11 | 14 (real, exact) | `Z/research/dirk11-width14-real-reflected-shell/tableau.json` | zero; a_14,14 = 0 | [X] read |
| 12 | 15 (minimum; real, degree-216 field) | `Z/research/dirk12-fifteen-midpoint-real-upper/README.md` ("an explicit first row and explicit literal terminal"); literal mod 131 `Z/research/dirk12-fifteen-midpoint-prime-fields/witness-131-111-57-69.json` | zero | [Q] real; [M] mod 131: all 7,813 trees through order 12 hold, row 1 zero, a_15,15 = 0 |
| 12 | 17, 18, 19, 20 (rational, ring versions) | `Z/research/dirk12-*/tableau*.json` | zero | [X] read |
| 13 | 18 (minimum; real) | `Z/research/dirk13-eighteen-repeated-pair-real/` (8 old rows, then 10 new); old rows `Z/research/dirk13-two-free-copy-eight-bank/generic-eight.json` | zero (a_21 = a_22 = 1/8, c_2 = 1/4) | [X] read from the old bank; placement [Q] |
| 14 | 21 (Zhang's best; ours 20) | `Z/research/dirk14-twenty-one-restored/` | same old 8-row bank | [Q] |

Scan of the tableau JSON files in `Z/research/*dirk*/` [X, reading], as check B states it (B-2; the first version
said "all 129 tableau JSON files" without a criterion, and that count is not reproducible from `dirk_scripts/`). Criterion
of check B (`realization/checks/zhang_review_b/code/dirk_json_scan.py`): any value under a key `A` that is a square or
triangular list of lists, at any depth; entries tested for exact zero, including Zhang's rational-function format
`[num coeffs, den coeffs]`. Of 691 JSON files under `research/*dirk*/`, **110 files with 142 Butcher matrices** lie in
DIRK folders not named SDIRK/strict, and **exactly one of these matrices has a nonzero first row**: the 21-stage
extrapolated midpoint rule of order 12 (`dirk12-factorial-midpoint-21/tableau21.json`, a_11 = c_1 = 1/2, not a record).
16 files (21 matrices) lie in SDIRK/strict folders, all with nonzero first rows: strict SDIRK tableaux (common nonzero
diagonal) have c_1 = gamma != 0 by definition. I did not find stored tableaux for Zhang's DIRK records at orders 3-6, 8, 9, or
read his order 15-20 constructions (24-42 stages, all worse than ours).

**Highest order at which a minimal DIRK with c_1 != 0 is known:** no record tableau in Zhang's archive has
c_1 != 0 at orders >= 7. Below that, from quick searches here [N]: order 4 with 3 stages and order 5 with 4 stages
have methods with a_11 = 0.4 and 0.3, no zero row and no stage with c = 0 (so no origin row at the start: type N
there); stored in `dirk_methods/` (orders hold to 5e-17 and 1.4e-15 in a separate program; order p+1 fails).
**Correction (B-1):** the stored order-5 4-stage method `dirk_methods/s4_p5_c1nonzero.txt` lies next to a *singular*
solution, and its entries are accurate only to about 2e-6 (unconstrained Gauss-Newton at 60 digits converges only
linearly, with b_1 -> 0 and a_44 -> 0). With b_1 = a_44 = 0 imposed, it converges quadratically to residual 1.2e-47
with a Jacobian of full column rank [N, check B]: the nearby method has **b_1 = 0 and a_44 = 0** (the stored values
-3.7e-14 and 4.4e-7 are artifacts), still a_11 = c_1 = 3/10, no zero row and no node equal to 0
(c = 0.3, 0.155051, 0.644949, 1). Use the refined tableau
`realization/checks/zhang_review_b/methods/s4_p5_dirk_a11_3over10_b1_0_a44_0_refined.txt` (orders <= 5 hold to 6e-48,
order 6 fails). The 3-stage order-4 method refines quadratically to 7.8e-62 (a one-parameter family):
`realization/checks/zhang_review_b/methods/s3_p4_dirk_a11_2over5_refined.txt`. Both have the minimal number of stages
for their order (our Theorem 10, and Zhang's table) [P, check B]. At
order 6 with 5 stages, 32 starts with a_11 = 0.25 gave no solution (best residual 2e-4) while the control a_11 = 0
found one: consistent with type O being forced at p = 6 (below). At order 2 the 1-stage method is the implicit
midpoint rule, c_1 = 1/2 forced. At orders 7, 9, 11 my search was too slow on the laptop (the positive control at
order 7 also failed), so nothing is concluded there.

So: **the highest order with a known minimal DIRK with c_1 != 0 is 5** [N]; orders 7, 9, 11 are open;
at p = 6, 8, 10, 12-16 an origin row at both ends is forced (next paragraph).

**What is proved about c_1 = 0.**
- Ours: `../dirk/order18_30/NOTES.md`, Section A [P given checked lemmas]: every DIRK method with the fewest stages
  has an origin row at both ends for p in {6, 8, 10, 12, 13, 14, 15, 16}, because an end of type N costs more stages
  than the known methods. **Caveat [P*]:** an origin row u gives a stage l (the last in supp u) with
  a_ll = c_l = 0 whose row of A is a combination of earlier rows of stages with c = 0; it need not be a literal zero
  row (example: rows 2 and 3 equal to (1,-1,0) and alpha(1,-1,0), alpha != 1, c_2 = c_3 = 0, u = e_3 - alpha e_2).
  The change of basis of Lemma 2 that makes it a zero row preserves the conditions for linear problems only, not
  the nonlinear ones. So "after reordering c_1 = 0" (remark at the end of Section A there) is proved only when that
  row is literally zero. Suggest rewording it to "after the change of basis of [D], Lemma 2". (Check A, Section 3.4,
  confirmed the caveat exactly with a 3-stage example: the change of basis preserves the linear word weights but changes
  the weight of the tree [[.],[.]].)
- Zhang [Q]: (i) C(2) implies a literally zero first row (g_1 = c_1^2/2); stated in many notes, e.g.
  `Z/research/dirk14-width-twenty-original-terminal-rank-ingress/README.md`, Section 3. (ii) At order 14 with 20
  stages, if L_7(c) is pure (his delta = 1), a nonzero first row is forced, so c_1 = a_11 != 0; in the window
  (e_6, e_7, e_11) = (13, 14, 20), which that note treats, also b_1 = 0
  (`Z/research/dirk14-width-twenty-unmarked-full-eleven-quadratic-support-three/README.md`, Section 1; A-9: the first
  version attached b_1 = 0 to every delta = 1 case).
  (iii) At order 12 with 15 stages, the non-C(2) branch "cannot have any literal zero row"
  (`Z/research/dirk12-fifteen-frame/README.md`); he has many scoped exclusions of this branch (75 folders
  `dirk12-fifteen-*`) but no complete theorem that C(2), hence c_1 = 0, is forced. (iv) A lower bound when only the
  first diagonal entry is zero ("EDIRK"): s >= 1 + Q(p-1), Q(u) = floor((floor((u+1)^2/4)+1)/2)
  (`Z/lower-bounds/first-zero-corank-one-floor.md`). I found no theorem of Zhang that an explicit first stage is
  forced at a minimal stage count.

## 2. Question 2: lower bounds, order 14, and techniques

**Results [Q, `Z/lower-bounds/README.md`, `Z/CURRENT.md`].** Zhang: DIRK order 14 needs 19 stages in characteristic
0 and 20 over ordered fields; the real exclusion of 19 stages is a written case analysis with exact replays
(`Z/research/dirk14-width-nineteen-original-complete-audit/`); real interval "20-21", upper 21
(`dirk14-twenty-one-restored`). His characteristic-0 DIRK lower bounds at p = 12..20: 15, 18, 19, 21, 22, 24, 25,
27, 29; ours (FINDINGS 58): 15, 18, 20, 23, 25, 28, 30, 33, 35. Ours are stronger at 14-20, hold in every field of
characteristic 0, and use only linear problems; ours at 14 and 15 are attained (FINDINGS 70, 75). His
arbitrary-ring DIRK bounds (e.g. 19 at order 14) are a scope we do not cover. 2,234 of his research folders are
`dirk14-*`; 407 (`dirk14-width-twenty-*`) are steps toward excluding **20** stages at order 14, which FINDINGS 70 says exist.

**Our 20-stage methods in Zhang's rank language [X/N].** For all three methods in
`../dirk/order14_nonlinear/methods/` (91 digits; ranks by Gram-Schmidt at 110 digits, tolerance 1e-45):
(e_0..e_11) = (1, 2, 3, 5, 7, 9, 12, 15, 17, 18, 19, 20); C(2) holds (|Ac - c^2/2| < 6e-86); first row zero;
c_20 = 1, a_20,20 = 0, b_20 != 0; D_1 = D_2 = 0 (< 1e-88); the unit vector e_20 lies in E_7 (distance 4e-87). So
f_3 = 1, (f_6, f_7) = (5, 7), delta = 0. All of these agree with Zhang's general necessary conditions for 20-stage
order-14 tableaux (`dirk14-width-twenty-original-terminal-rank-ingress`, `dirk14-width-twenty-terminal-one-cubic-normalization`:
e_6 <= 14, 14 <= e_7 <= 15, strict gains to E_11, C(2) list containing (5, 7), D_1 = D_2 = 0 when E_11 is full,
e_s in E_7 at e_7 = 15). These are real results: e_6 <= 14 is in terminal-rank-ingress, Section 2; the cap e_7 <= 15
is in terminal-one-cubic-normalization, line 3 ("For any real 20-stage ordinary lower triangular method of order 14
with b_s != 0 ..."), while terminal-rank-ingress alone allows e_7 = 16 when D_2 = 0 (A-8). **Our methods lie in the window (e_6, e_7, e_11) = (12, 15, 20), which Zhang does not
treat anywhere** (his notes treat (13,14,20), (13,14,19), (13,15,19), (12,14,20), (12,14,19); for C(2) with
f_6 = 5 at e_7 = 15 he writes only that "the unit-sixth argument is not used"). No contradiction.

**[P*] Over the reals, all of Zhang's e_7 = 14 windows are empty, by our lemmas and Zhang's real cap (A-8).** In a 20-stage order-14 DIRK (minimal, since 20 is
our lower bound): at a start of type O, polynomials in our linear E_7 are unique ([D] Lemma 3(a), 2*7 <= 14) and
d_7 >= 7 ([D] Lemma E), so e_7 >= dim E_7(linear) = 8 + d_7 >= 15. A start of type N needs at least 22 stages
(`../dirk/order18_30/NOTES.md`, Section A; also directly d_6 >= 7 by `../dirk/lower2/NOTES.md` Theorem 2, giving
e_6 >= 14; to reach e_7 >= 15 that way one also needs Zhang's strict growth E_6 < E_7, terminal-rank-ingress,
Section 2; not needed, since the count already excludes type N). With Zhang's cap e_7 <= 15, which holds **over the
reals for b_s != 0** (`Z/research/dirk14-width-twenty-terminal-one-cubic-normalization/README.md`, line 3; A-8; b_s != 0
is automatic here, since otherwise deleting the last stage gives 19 stages), **every real 20-stage order-14 DIRK has
e_7 = 15**, which removes his windows (13,14,*) and (12,14,*) over the reals, Zhang's setting (133 of his `dirk14-*`
READMEs name an e_7 = 14 window; 92 name an e_7 = 15 window; 407 folders are `dirk14-width-twenty-*`). Checked by check
A (Section 3.2): holds over the reals with this citation (the first version cited the cap without its source and
stated the result without "real").

**Techniques of Zhang that could help us** (ranked, [H]):
1. *Weighted multiplication.* For x pure of grade j and y in E_l with j + l <= p-1, b^T(x o y) = 0 (bushy trees),
   so diag(b) F_j is contained in Ann(E_{p-1-j}); Zhang uses diag(b): F_6 -> M_6 = Ann E_7 at order 14
   (`dirk14-width-twenty-unmarked-forward-core-weighted-coupling/README.md`). Consequence: where E_{p-1-j} is full,
   F_j lives on zero-weight stages (e.g. b o g = 0 in the non-C(2) case, `dirk12-fifteen-frame`); in general
   dim F_j - dim(F_j on zero-weight stages) <= n - e_{p-1-j}. Our Lemma R (`../real_certificates/NOTES.md`) is the
   special case x, y in E_k; the dimension form is sign-free, holds in characteristic 0, and uses nonlinear
   trees, so it is a candidate for the cases where linear tableaux exist (DIRK 16/25, 17/28; FINDINGS 76, 167) and
   for the order18_30 analysis (whose Proposition 1 makes E_9 = Ann(Fh_8): this inclusion then maps column defects
   into row defects).
2. *C(2) dichotomy.* Zhang splits every case by C(2). In our terms (type O): F_2 = span(g), so non-C(2) gives
   d_2 >= 1, d_3 >= 2, d_6 >= d_3 + 4 >= 6 ([D] Lemmas 4(d), D(ii)). Hence in `../dirk/order18_30/` Proposition 1(b),
   d_6 = 5 forces C(2) and non-C(2) forces d_6 = 6 [P*; checked by check A, Section 3.3: correct for linear problems
   over every field of characteristic 0]. All our record methods of orders 14-17 satisfy C(2), with
   zero-weight stages 2-4, 6 or 2-8 carrying the cubic defect [N]. Branching the 30-stage analysis this way, and
   using item 1 (b o g = 0 when g != 0), may shorten it.
3. *Order-preserving normalizations at the end:* A' = A - e_s D_1^T / b_s, then A'' = A' + w D_2^T with
   w = -e_r/(b_r y_r) + e_s/(b_s y_r) (r = last stage with b_r (1-c_r) != 0), which keep all rooted vectors through
   grade 12 (order 14) and make D_1 = D_2 = 0 and the last column zero
   (`dirk14-width-twenty-terminal-one-cubic-normalization/README.md`, Section 1). We have the first in
   situation (ii) of `writeup/proof/short_proofs.tex`; the second may be new to us.
4. *Real-field tools* (for type N and for linear-feasible cases): Gauss pooling (if L_q(c) is pure at p = 2q, the
   weights pooled by node equal the q-point Gauss rule under the stated rank conditions); "diagonal refund"
   tests at a first clean pivot, ending in an integral of a nonzero square; the weighted two-detector test (an
   invariant annihilator space needs two new dimensions). These are case-by-case and long; our sign-variation
   work (`../real_certificates/`) covers similar ground. Type N matters for us only at p = 17 (29 stages) and
   p >= 19; at order18_30 type N is already excluded by the count.
5. Zhang's lower-bound counts themselves (grade-six surplus f_6 >= f_3 + 4, parity, 3m-2 at order 2m >= 22) are
   weaker than ours; the grade-six surplus is our Lemma D(ii) (cited in [D]).

## 3. Question 3: upper bounds and constructions

[Q, `Z/upper-bounds/README.md`] Zhang's DIRK uppers at p = 12..20: 15, 18, 21, 24, 27, 30, 34, 38, 42; nothing
above order 20 except general constructions with many more stages (e.g. 209 rows at order 20,
`Z/research/quadrature-donor-realization/`). **No DIRK method with fewer stages than ours** (15, 18, 20, 23, 26,
29, 32, 36, 39 at 12-20). Strict SDIRK uppers (nonlinear): 13, 17, 20, 23, 26, 30, 34, 38, 43, 48, 54, 59 at
p = 9..20; lower bounds p(p+2)/8-type, equal to ours (FINDINGS 57). Construction ideas we use in similar form
already: zero-weight "ghost" stages at the start, a repeated node with two nonzero weights, an old forward bank
joined to a reversed new block. Not new to us [H]. The note `Z/research/output-frontier-transfer/ERK-DIRK-TRANSFER.md`
(adding two orders with about p/2 new rows when old weights may be reassigned) gives more stages per two orders
than our step of about 3 per order.

Inconsistencies inside Zhang's archive [Q]: the construction table in `Z/upper-bounds/README.md` lists DIRK 12 at
order 10 and 14 at order 11, but the same archive has an exact real 11-stage order-10 method
(`causal-profile-reduction/dirk-order10-eleven-real-algebraic.md`) and a real 13-stage order-11 method
(`dirk11-thirteen-k3-short-flag/REAL-ORDER11.md`, CURRENT.md "Real 13-stage DIRK11"). So the DIRK minimum is 11
at order 10 and 13 at order 11 over the reals (both equal to our Theorem 10).

## 4. Question 4: contradictions with our DIRK claims

**None found.** Checked: FINDINGS 57, 58, 59, 64, 65, 70, 75, 76, 79, 81, 88, 93, 94, 104, 111, 125 quote Zhang's
counts correctly (21, 24, 27, 30, 34, 38, 42; lower 19, 21, 22, 24, 25, 27, 29; 20 over the reals at 14); the README
DIRK table (15 and 18 attributed to Zhang) agrees with his archive; our 20-stage order-14 methods satisfy every
necessary condition of Zhang's width-20 analysis that I tested (Section 2). Items to fix on our side:
- `../dirk/lower/NOTES.md`, line 97: "at p = 11 the best method has 14" is outdated; Zhang now has a real 13-stage
  order-11 method (`Z/research/dirk11-thirteen-k3-short-flag/REAL-ORDER11.md`, committed 2026-11-29), so 13 (our
  Theorem 10) is the minimum (confirmed by check A).
- `../dirk/order18_30/NOTES.md`, Section A, last remark: "after reordering is c_1 = 0" (see the caveat in Section 1).
- FINDINGS 57, last sentence ("Our nonlinear SDIRK and DIRK methods at p <= 20 have more stages than those stated
  by Zhang") reads as if it covered general DIRK methods, which at 14-20 have fewer stages than Zhang's (FINDINGS
  70-125); worth rewording. It refers to the methods built in `realization/dirk/upper/NOTES.md` (the Section 5 SDIRK
  methods and the "Nonlinear DIRK methods" built with Lemma 2' and Theorem E, with a general lower triangular second
  block), written on 2026-12-08 (A-10; the first version of this note guessed, wrongly, that it meant constructions
  with all diagonal entries nonzero). Check A's suggested wording [H]: "The nonlinear SDIRK and DIRK methods
  constructed in `realization/dirk/upper/` have more stages than Zhang's; the later DIRK methods of FINDINGS 70-125
  have fewer at orders 14-20."

## 5. Reproduce

Scripts in `dirk_scripts/` (Python 3 with mpmath, numpy, scipy; paths as arguments; each under 1 minute):
`ranks.py FILE 11` (e_j, a_11, c_1, zero rows), `c2.py FILES` (C(2), cubic-defect support, zero weights),
`zcheck.py FILE` (D_1, D_2, e_s in E_7), `modcheck.py JSON P` (all trees mod a prime for Zhang's finite-field
literals), `lowsearch.py`/`lowsearch2.py`/`dump.py` (small searches), `ordchk.py FILE P` (order check).
Methods found: `dirk_methods/s3_p4_c1nonzero.txt`, `dirk_methods/s4_p5_c1nonzero.txt` (double precision; the order-5
file is accurate only to about 2e-6, see B-1). Refined versions (60 digits, check B):
`realization/checks/zhang_review_b/methods/s3_p4_dirk_a11_2over5_refined.txt` and
`realization/checks/zhang_review_b/methods/s4_p5_dirk_a11_3over10_b1_0_a44_0_refined.txt` (b_1 = a_44 = 0).

Open: c_1 != 0 at minimal stage count for p = 7, 9, 11 (count allows one end of type N). The [P*] items were checked
once (check A); the order-6 search and the quoted counts of Zhang's folders were not rechecked.
