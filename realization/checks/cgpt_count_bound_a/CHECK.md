# Check A of `../cgpt_count_bound/CLAIM.md` (ChatGPT: linear terms 7/2 and 3, exact count, triangular fronts)

Date: 2026-12-15. Independent check by an AI agent (check A) for the realization supervisor; not a review by a human
specialist, not formalized. Check B was not read. No code from `cgpt/` was run or imported; `cgpt/lower-bound-slack-constructions.md`
was read as text.

Labels: [P] proved by hand here (every step rederived), [X] exact computation (integers or rationals), [M] exact
computation modulo the prime P = 2147483629 (a nonzero residue proves a failure; zeros are evidence, not proof),
[N] floating-point number, [Q] quoted (location given).

Notation (as in `realization/nonlinear/PROOF.md`, "PROOF" below). T(m) = m(m+1)/2. r_i = least integer r >= 0 with
T(r) >= i (r_0 = 0). F(m) = r_1 + ... + r_m. U(m) = T(r_m - 1) for m >= 1, U(0) = 0. h(m) = number of r >= 1 with
T(r) <= m. Delta(q,K') = F(K') - F(q) + U(K') (PROOF, Delta). D(n) = number of stages of the dense-order-n method of
PROOF step 4, with D(1) = 1, D(2) = 2 and, for n >= 3, K' = n-1, q = floor((n-1)/2). E(n) = D(n) - F(n). For the
order p: n = floor((p-1)/2), e = p-n-2. "As written" = PROOF steps 3-5 with a free stage at every new front (K'-q per
generation); "refined" = a free stage only at fronts f that are triangular numbers with q < f < K' (PROOF, paragraph
"Fewer auxiliary stages"; `cgpt/lower-bound-slack-constructions.md`, section "A uniform saving..."). In both, the
endpoint (step 5) is as written: it adds n + 1 + Delta(0,e) + e stages. A "front" f_n, a "layer", the pool, rows of
order j and the properties (a), (b), (c) are those of PROOF steps 1-3.

## Verdicts

| Claim | Verdict |
|---|---|
| 1. As written: a(p) <= floor((2/3)p^{3/2} + (7/2)p) for p >= 3 | **correct** [P]; the count also checked for p = 3..20000 [X] |
| 2. Refined: a(p) <= floor((2/3)p^{3/2} + 3p) for p >= 3 | **correct** [P] (given claim 4); the count checked for p = 3..20000 [X] |
| 3. Exact formula, F identities, F bound, table | **all correct**: identities and bound [P], and [X] for m <= 20000; the formula equals a layer-by-layer simulation of PROOF and `construction(p)` of `figures/stage_bounds.py` for p = 3..20000 [X]; all ten table entries [X] |
| 4. The triangular-front refinement is correct | **correct** [P]. The written argument is right in substance but is a sketch; three points must be written out (below). Methods built with the refinement have exactly the refined stage count and order exactly p: all trees for p = 3..13 [M], over Q for p = 3..12 [X], power series up to p = 200 [M] |

No counterexample was found, and none can exist by the proofs below.

## Claim 3: identities, bound, formula, table

**F(m) = m r_m - binom(r_m+1, 3)** [P]. With R = r_m >= 1: r_i = j for exactly j indices i in (T(j-1), T(j)], so
F(m) = sum_{j<R} j^2 + R(m - T(R-1)) = (R-1)R(2R-1)/6 + Rm - R^2(R-1)/2 = Rm - (R+1)R(R-1)/6. m = 0: both sides 0.

**F(m) = max_{j >= 0 integer} g(j), g(j) = jm - (j^3-j)/6** [P]. g(j+1) - g(j) = m - T(j). T(j) < m iff j < r_m,
so g increases up to j = r_m and does not increase afterwards; g(r_m) = m r_m - binom(r_m+1,3).

**F(m) <= (2 sqrt2/3)(m+1/6)^{3/2}** [P]. g extended to real j >= 0 has derivative m + 1/6 - j^2/2, zero at
j* = sqrt(2(m+1/6)); g(j*) = j*(m+1/6) - j*^3/6 = (2/3) j*(m+1/6) = (2 sqrt2/3)(m+1/6)^{3/2}.

**Formula of CLAIM.md** [P]. n_{j+1} = floor((n_j+1)/2) - 1 = floor((n_j-1)/2), the q of step 4 for n_j, since
floor(floor(x/2^j)/2) = floor(x/2^{j+1}). With J = floor(log2(n+1)) - 1, (n+1)/2^J lies in [2,4), so n_J is 1 or 2
and n_j >= 3 for j < J. Each summand is step 4's count D(q) + (q+1) + Delta(q,K') + C with K' = n_j - 1:
F(n_j-1) - F(n_{j+1}) + U(n_j-1) = Delta(n_{j+1}, n_j-1). For the refinement, h(n_j-2) - h(n_{j+1}) counts the
triangular numbers T with n_{j+1} < T <= n_j - 2, which are those strictly between q and K' (n_{j+1} <= n_j - 2 for
n_j >= 3). The first term n_J = D(n_J), and n + 1 + F(e) + U(e) + e is step 5.

Computations (`code/counts.py`, `logs/counts_20000.log`, `logs/construction_*.log`) [X]:
- r_i by its closed form equals r_i by a loop (i < 10^5); F(m) by summation equals m r_m - binom(r_m+1,3) and
  6 max_j g(j); 243 F(m)^2 <= (6m+1)^3 (the bound, squared); U(m) <= m-1: all m = 0..20000.
- Three independent counts agree for every p = 3..20000: (i) a layer-by-layer simulation of PROOF steps 3-5 written
  here (fronts f_n = max(q, #{i: i+r_i-1 <= n}), n - f_{n-1} stages in layer n, a free stage when the front
  advances, the pool, the endpoint), as written and refined; (ii) CLAIM.md's nonrecursive formula with the closed form
  of F; (iii) `construction(p)` of `figures/stage_bounds.py` (as written; extracted from the file unchanged).
- Table of CLAIM.md: p = 20, 50, 60, 100, 1000 give 90/85, 348/333, 449/429, 932/896, 24347/23886 (as written /
  refined): all ten values are correct.

## Claims 1 and 2: the inductions and the endpoint

**Recursion** [P]. Step 4 gives D(n) = D(q) + q + 1 + F(n-1) - F(q) + U(n-1) + C for n >= 3, with C = n-1-q (as
written) or C = #{triangular f: q < f < n-1} (refined). F(n-1) = F(n) - r_n, hence
E(n) = E(q) + q + 1 + U(n-1) + C - r_n. (Equality for these counts; the claim writes <=.)

Facts used [P]: U(m) = T(r_m - 1) <= m - 1 for m >= 1 (T(r_m - 1) < m by minimality of r_m), so U(n-1) <= n-2 for
n >= 2; q = floor((n-1)/2) <= (n-1)/2, so 4q <= 2n-2; in the refined case C <= #{r >= 1: T(r) < n} = r_n - 1 < r_n.

**As written: E(n) <= 4n** [P]. Base: E(1) = 1 - 1 = 0 <= 4, E(2) = 2 - 3 = -1 <= 8. Step (n >= 3, q >= 1, the
hypothesis E(q) <= 4q): E(n) <= 4q + q + 1 + (n-2) + (n-1-q) - r_n = 4q + 2n - 2 - r_n <= 4n - 4 - r_n <= 4n.

**Refined: E(n) <= 3n** [P]. Same base (0 <= 3, -1 <= 6). Step: E(n) <= 3q + q + 1 + (n-2) + (C - r_n)
<= 4q + n - 1 <= 3n - 3 <= 3n.

Both checked [X] for n = 1..20000, in the sharper forms E(n) <= 4n - 4 - r_n and E(n) <= 3n - 3 for n >= 3.

**Endpoint** [P]. a(p) <= D(n) + n + 1 + F(e) + U(e) + e = F(n) + F(e) + E(n) + n + 1 + U(e) + e.
- p odd, p = 2k+1: n = k, e = k-1. p even, p = 2k: n = e = k-1. So n + 1/6 <= p/2 - 1/3 and e + 1/6 <= p/2 - 5/6,
  both <= p/2, and F(n) + F(e) <= 2 (2 sqrt2/3)(p/2)^{3/2} = (2/3)p^{3/2}.
- e >= 1 iff p >= 4. Then U(e) <= e-1, and the rest is <= E(n) + n + 2e: at most 5n + 2e (as written) and 4n + 2e
  (refined). p = 2k+1: 5n + 2e = 7k - 2 <= (7/2)p = 7k + 7/2, and 4n + 2e = 6k - 2 <= 3p = 6k + 3. p = 2k:
  7k - 7 <= 7k and 6k - 6 <= 6k.
- e = 0 only at p = 3 (k = 1, odd) among p >= 3: the count is D(1) + 1 + 1 = 3, below both bounds (12 and 13).
- a(p) is an integer, so a(p) <= x implies a(p) <= floor(x).

Checked [X] for every p = 3..20000 and both counts, by exact integer comparison (6s - 3cp <= 4p^{3/2}, squared when
both sides are positive). The old bound (2/3)p^{3/2} + 4p of PROOF also holds for the as-written count there.

Observation [N]: the largest value of (count - (2/3)p^{3/2})/p for p <= 20000 is 3.454 (as written) and 2.961
(refined), both at p = 19465, and E(n)/n reaches 3.955 and 2.966 at n = 19505. So the linear coefficients 7/2 and 3
are close to the best possible for these two counts; they cannot be lowered much by a better estimate alone.

## Claim 4: is the triangular-front refinement correct?

**Verdict: yes** [P]. Step by step:

1. **What step 4 needs from step 3.** Step 4 extracts the dense output from the rows B_d of order K' for the
   coefficients of t^d, that is, from (a) at K' only. The next generation only evaluates Y; step 5 only uses Y and
   the evaluations Y(x_i). So in step 4, (b) and (c) are not needed at K'. Step 5's second system is a separate use
   of step 3 (linear sense, q = 0, K' = e) and keeps its e free stages in both counts, and (b) there (needed for
   rho_s != 0). The refinement does not touch it. [P]
2. **(a) does not depend on the free stages.** The claim "(a) with f_n" in step 3 uses only the layer rows,
   delta_1 and Lemma 3 of LOWER; the free stage is added after the layer and is not used by later g or m'. [P]
3. **(b) is used in step 3 only to propagate (b)** (in "(b) for f", which needs (b) at f-1 for a generic m' that
   is nonzero everywhere). Nothing else in step 3 or step 4 reads (b). So the refined generation may drop (b). [P]
4. **(c) is used only in "z != 0 in layer n"**, at the front f_{n-1}. Since f_n increases by at most 1 and reaches
   K' only at the last layer n = h' = K' + r_{K'} - 1, the fronts used are q, q+1, ..., K'-1, and the null row at f
   is needed only from the first layer n with f_{n-1} = f, which is the layer after the one where the front reaches
   f. So no null row (hence no free stage) is needed at K'. (This is the earlier check's remark 2,
   `../nonlinear/CHECK.md`.) [P]
5. **Front q:** the divided difference on the q+2 nodes (q >= 1 in step 4). Unchanged. [P]
6. **Non-triangular front q < f < K': a null row exists without a new stage** (surplus). Let n0 = f + r_f - 1, the
   layer after which f_{n0} = f. For f <= n' <= n0, f_{n'-1} <= f-1, so layer n' contains stages with the labels
   f, ..., n', each of order min(label, K') >= f. These are T(r_f) distinct new stages. The row of each is
   z delta_s - m with z != 0 at its own stage s and m supported on earlier stages, so the T(r_f) rows and
   delta_1 (stage 1 is earlier than all of them) are linearly independent. Restricted to order f their functionals
   lie in P_f^*, of dimension f+1. If T(r_f) > f, which holds exactly when f is not triangular, some nonzero
   combination eps has functional 0. It is a row of order f in the nonlinear sense (rows of order >= f restricted to
   order f; R2 and R3 weaken as the order decreases), and it is supported on stages of the current generation, all
   with v_s >= q+1. [P]
7. **Triangular front q < f < K': one free stage** as in step 3: any row m' of order f-1 (m' = 0 allowed; then the
   stage is the evaluation U = y0 + g k with g of order f-1 for nu'(f) = integral of f over [0,x], and z = nu'(1) = 1),
   a new node x, and beta with z != 0. Its row r has order f and is nonzero at the new stage; (a) at f gives an older
   row with the same functional; the difference is a nonzero null row. This uses (a) at f-1 and f, not (b). By step
   2 the new stage has v >= min(f+1, v on supp m') >= q+1, so it may be used in later m'. [P]
8. **z != 0 in layer n** goes through verbatim: it uses only that eps != 0 is a row of order f_{n-1} with
   functional 0 whose support has distinct nodes (all nodes of one generation are distinct), so that
   phi(x) = eps(C-x)^{-1}1 is a nonzero rational function; the order of choices (nu; then for each layer the nodes
   with phi(x_u) != 0, rho, theta) is unchanged, because eps is fixed before layer n is built. [P]
9. **Count.** Each generation adds q+1 + Delta(q,K') + #{triangular f: q < f < K'} stages. [P]

**Where the written argument is incomplete** (presentation, not substance; nothing new is needed):
- PROOF's paragraph is one sentence. Step 3 as stated promises (a), (b), (c) at K', and step 5 needs that full
  statement. A refined version of step 3 (or a remark) should state what it delivers: (a) at K' and, during the
  construction, a null row at every front q <= f < K'; and step 4 should cite that version.
- The surplus argument should say why the T(r_f) + 1 rows are independent (distinct last stages with z != 0, and
  delta_1) and that they exist before the first layer that needs the null row (item 6 above). The cgpt note says
  the first; PROOF says neither.
- The cgpt note says that sum_i eps_i/(c_i - x) is nonzero "for distinct pool nodes". eps is supported on pool and
  layer stages, so the reason is that all nodes of the generation are distinct (true by construction).
- PROOF states a(p) <= (2/3)p^{3/2} + 3p + O(sqrt p) for the refinement; the induction above gives it without the
  O(sqrt p) term (claim 2).

### Tests of claim 4 (own implementation)

`code/build.py` is a modified copy of the earlier independent check's `../nonlinear/build.py` (not of
`realization/nonlinear/build/`). Modes: `proof` (as written), `tri` (refined, evaluation free stage),
`trigen` (refined, free stage with a generic m' = random combination of rows of order f-1), `trinofree` (control:
refined count minus the triangular free stages, so no null row after a triangular front), `plain` (unchanged from
the earlier check). In `tri` and `trigen` the code asserts at every front: exactly 1 + T(r_f) rows of order >= f;
their functionals span P_f^* (kernel dimension exactly T(r_f) - f, so zero at triangular fronts); the null row is
nonzero, has functional 0 computed from the nodes (R1) and is supported on accurate stages. In every layer that has a
null row (all modes, also the endpoint's second system) it computes dz_u/dtheta and asserts that it equals
-phi(x_u)/prod_{v<u}(x_u - x_v), the formula of PROOF step 3, and is nonzero. `code/verify.py` (tree and series tests
that use only A, b and the dense weights) is the earlier check's file, unchanged.

| Test | Result |
|---|---|
| `run_trees.py 13 3` [M], modes proof, tri, trigen, trinofree, p = 3..13, three seeds | order exactly p on all rooted trees (every tree of order p+1 fails); stage count = `acount` = layer simulation of `counts.py` (as written / refined); dense order exactly K'+1 of every generation on all trees; one A entry pair perturbed (row sum kept): order 2; b perturbed (sum kept): order 1 |
| `rational.sh tri 12`, `rational.sh trigen 11` [X] | over Q, p = 3..12 (tri) and 3..11 (trigen): all trees through order p hold, all trees of order p+1 fail (verify.py); independently `realization/checks/tools/spancheck/spancheck.py`: exit 0 at order p, exit 1 (first failure at order p+1) for every tableau |
| `run_series.py tri 5..40 50 60 70 80 100 120 150 200` [M] | order exactly p for a 3-dimensional nonlinear system; dense order exactly K'+1 of every generation; smallest stage-error valuation of each generation q+1; stage count = refined count |
| `run_series.py trigen 5..40 50 60 80 100 150` [M] | the same |
| `run_series.py proof 5 8 11 14 20 30 60 100` [M] | control (as written): the same, with the as-written counts (932 at p = 100) |
| `run_grid.py 10` [M] | step 4 alone for every 1 <= q <= 10 and q < K' <= 2q+1, modes tri and trigen (130 generations, 96 free stages, 344 surplus fronts, 3702 slope assertions): dense order exactly K'+1, count D(q) + q+1 + Delta(q,K') + #triangular |
| `run_series.py trinofree 11 13 20 30 60 100` and `run_trees.py` (trinofree) [M] | control: these methods also have order exactly p |

Stage counts of the built refined methods: 3, 5, 7, 11, 16, 19, 22, 28, 35, 39, 43 at p = 3..13; 85, 241, 333, 429,
656, 896, 1155, 1581, 2385 at p = 20, 40, 50, 60, 80, 100, 120, 150, 200 (all p <= 40 in `logs/run_series_tri.log`).
All equal the refined count.

**What the tests can and cannot show.** The `trinofree` control has the correct order too: with random choices
z != 0 holds whether or not a null row exists, as for the earlier check's `plain` construction. So the order tests
show that the refined tableaux are what the construction claims, but they cannot show that the genericity argument
needs the free stage or the surplus null row. That part rests on the proof above; the computations check its
ingredients: the dimension count of item 6 (kernel dimension T(r_f) - f at every front, zero at triangular fronts,
so the free stage is needed there for this argument), and the slope formula of item 8 at every layer stage.

Methods: `methods/` holds the rational tableaux of the refined construction (tri, p = 3..12; trigen, p = 11), each
checked as above. They are not records (fewer stages are known for p <= 32: README).

## Not checked

- The no-auxiliary endpoint and the bound (2/3)p^{3/2} + (5/2)p + O(sqrt p) in `cgpt/lower-bound-slack-constructions.md`
  (not part of the claims), and the endpoint-slack constructions in the first part of that file.
- Lemma 3 of LOWER and the rest of PROOF (checked earlier, `../nonlinear/CHECK.md`); here they are used as given.
- Orders beyond p = 13 on all trees; for p up to 200 only power series for one random system modulo one prime.
