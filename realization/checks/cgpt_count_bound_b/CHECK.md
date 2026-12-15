# Check B of ChatGPT's count claim for the construction of FINDINGS 55

Date: 2026-12-15. Checker: an agent (check B), for the realization supervisor. Claim: `../cgpt_count_bound/CLAIM.md`.
Proof checked: `../../nonlinear/PROOF.md` (steps 2-6 and the paragraph "Fewer auxiliary stages"), with
`cgpt/lower-bound-slack-constructions.md` (second section, "A uniform saving from surplus rows in the dense
construction"). I did not read `../cgpt_count_bound_a/`; I ran no code from `cgpt/`.

Labels: [P] proved (here: every step checked by hand), [X] exact computation (integers, or exact rational arithmetic),
[M] computation modulo the prime P = 2147483629 (evidence, not proof), [N] numerical, [Q] quoted.

## Verdicts

| Claim | Verdict |
|---|---|
| 1. As written (K'-q free stages per generation): at most floor((2/3)p^{3/2} + (7/2)p) stages for every p >= 3 | **correct** [P]; the count also satisfies it for every p = 3..20000 [X] |
| 2. Triangular-front refinement: at most floor((2/3)p^{3/2} + 3p) stages for every p >= 3 | **correct** [P], given claim 4; also [X] for p = 3..20000 |
| 3. Exact counts: nonrecursive formula, F(m) = m r_m - binom(r_m+1,3) = max_j (jm - (j^3-j)/6), F(m) <= (2 sqrt2/3)(m+1/6)^{3/2}, table | **all correct**: identities [P] and [X] (m <= 10^6); formula = closed-form recursion = `construction(p)` of `figures/stage_bounds.py` for every p = 3..20000, and = the step-by-step (layer by layer) count of PROOF.md for p = 3..2000 [X]; the five table rows agree [X] |
| 4. The refinement itself (free stage only at triangular fronts q < f < K') | **correct** [P]: (a), (c) and the z != 0 argument hold as stated; (b) is not needed in step 4. No gap found; PROOF.md's paragraph is a correct but compressed version of 3.1-3.4 below. Supported by builds of the refined construction: rational methods checked exactly over Q (spancheck) for p = 3..20 (85 stages at p = 20), all rooted trees modulo P for p = 3..13 (two builds each), power series modulo P for p = 3..70, 80, 100, with the stage count equal to the refined formula in every build |

The linear coefficients 7/2 and 3 appear to be the right ones for these two counts: (count - (2/3)p^{3/2})/p is
3.4975 and 2.9978 at p = 10^7, and the slack below the bounds stays between about 6 sqrt(p) and 8.5 sqrt(p) [N];
section 1.4 explains why [H].

## 1. Claims 1 and 2 (the two bounds)

Notation (PROOF.md): T(j) = j(j+1)/2; r_m = least j >= 0 with T(j) >= m (r_0 = 0); F(m) = sum_{i=1}^m r_i;
U(m) = T(r_m - 1) for m >= 1, U(0) = 0; Delta(q,K) = F(K) - F(q) + U(K) for K > q. D(n) below denotes the count of
the construction (an upper bound for the least number of stages of a method of dense order n), D(1) = 1, D(2) = 2,
and for n >= 3 q = floor((n-1)/2) = ceil(n/2) - 1, K' = n-1. E(n) = D(n) - F(n).

### 1.1 Inequalities verified by hand [P]

1. *Recurrence.* Step 4 gives D(n) <= D(q) + (q+1) + Delta(q,K') + C with C the number of free stages: C = K' - q
   as written (one per front q+1..K'), and C = #{f : q < f < K', f triangular} refined. The hypotheses of step 4
   hold for n >= 3: q >= 1, q < K' (n-1 > floor((n-1)/2) for n >= 3) and K' <= 2q+1. With K' = n-1 and
   F(n-1) = F(n) - r_n: E(n) <= E(q) + q + 1 + U(n-1) + C - r_n. (Correct as stated in CLAIM.md.)
2. *U(m) <= m-1 for m >= 1*, since T(r_m - 1) < m by minimality of r_m. So U(n-1) <= n-2 (n >= 2).
3. *As written:* E(n) <= E(q) + q + 1 + (n-2) + (n-1-q) - r_n = E(q) + 2n - 2 - r_n. With E(q) <= 4q and
   2q <= n-1: E(n) <= 2(n-1) + 2n - 2 - r_n = 4n - 4 - r_n <= 4n.
4. *Refined:* the triangular numbers T(j) < n-1 have j <= r_{n-1} - 1 <= r_n - 1, so C <= r_n - 1 (CLAIM.md says
   C <= r_n, also true). Then E(n) <= E(q) + q + 1 + (n-2) = E(q) + q + n - 1 <= 4q + n - 1 <= 2(n-1) + n - 1
   = 3n - 3 <= 3n.
5. *Base cases:* r_1 = 1, r_2 = 2, so F(1) = 1, F(2) = 3, E(1) = 0 <= 3, E(2) = -1 <= 6. The recursion uses
   q < n with q >= 1, so strong induction from n = 1, 2 covers all n.
6. *Endpoint (step 5).* p >= 3, n = floor((p-1)/2) >= 1, e = p-n-2 in {n-1, n}, so 0 <= e <= n as step 5 needs.
   The count is D(n) + n + n2 with n2 = 1 + Delta(0,e) + e (step 3 in the linear sense with q = 0 and e free
   stages; Delta(0,0) = 0), i.e. D(n) + n + 1 + F(e) + U(e) + e. This is exactly `construction(p)` in
   `figures/stage_bounds.py` (which writes Delta(0,e) + e only for e >= 1; for e = 0 both are 0).
7. *e = 0 only for p = 3* (e = 0 needs n = 1 and p odd). For p = 3 the count is D(1) + 1 + 1 = 3, and both bounds
   hold (3 <= 3.46 + 9).
8. *e >= 1:* U(e) <= e - 1. Total = F(n) + F(e) + E(n) + n + 1 + U(e) + e <= F(n) + F(e) + [E(n) + n + 2e], with
   E(n) + n + 2e <= 5n + 2e (as written) and <= 4n + 2e (refined).
9. *n + 1/6 <= p/2 and e + 1/6 <= p/2:* for p odd n = (p-1)/2, e = (p-3)/2; for p even n = e = (p-2)/2.
   With F(m) <= (2 sqrt2/3)(m+1/6)^{3/2} (section 3): F(n) + F(e) <= 2 (2 sqrt2/3)(p/2)^{3/2} = (2/3)p^{3/2}.
10. *Linear terms:* p odd: 5n + 2e = (7p-11)/2 and 4n + 2e = 3p - 5; p even: 5n + 2e = (7p-14)/2 and
    4n + 2e = 3p - 6. So the totals are <= (2/3)p^{3/2} + (7/2)p and <= (2/3)p^{3/2} + 3p, and, being integers,
    <= the floors.

So claims 1 and 2 are proved, claim 2 under the refinement of claim 4. The proof in CLAIM.md is complete; the only
imprecision is cosmetic (C <= r_n - 1 holds, C <= r_n is what is used).

### 1.2 Computation [X]

`code/counts.py 20000 1000000` (log `logs/counts_20000.log`), exact integers only:
- E(n) <= 4n (as written) and E(n) <= 3n (refined) for n = 1..9999; the largest values of E(n) - 4n and E(n) - 3n
  are -4 and -3 (at n = 1).
- the step-by-step counts of PROOF.md (layers n = q+1..h' with stages f_{n-1}+1..n, the fronts f_n from their
  definition, the free stages counted at each front advance; endpoint with its e free stages), computed without the
  closed forms, equal the closed-form recursion for every p = 3..2000, for both variants;
- the closed-form recursion = CLAIM.md's nonrecursive formula (both lines of C_j) for every p = 3..20000;
- `construction(p)` of `figures/stage_bounds.py` (the function's source unchanged, extracted with ast) = the
  as-written count for every p = 3..20000 (p <= 2000 in `counts.py`, the rest in 12 parallel pieces,
  `code/construction_cmp.py`, `logs/construction_cmp.log`);
- both bounds hold for every p = 3..20000, tested as 6 count - 21p <= 4 p^{3/2} and 6 count - 18p <= 4 p^{3/2} by
  squaring integers; no failure. The least slack in units of p over this range is 0.046p (as written) and 0.039p
  (refined), both at p = 19465 [N].
- the cgpt note's other figures, 847 at p = 100 and 23,387 at p = 1000 (refined dense part and an endpoint without
  its e free stages), are the refined counts minus e (896 - 49, 23886 - 499) [X]. That variant is not part of
  CLAIM.md and was not checked further.

### 1.3 Small orders [X]

Counts (as written / refined) for p = 3..30: 3/3, 5/5, 7/7, 11/11, 17/16, 20/19, 24/22, 30/28, 36/35, 40/39, 45/43,
49/47, 57/53, 65/61, 74/70, 79/75, 85/80, 90/85, 96/90, 101/95, 109/104, 119/114, 130/125, 136/131, 144/137,
150/143, 157/149, 163/155. The refinement removes nothing for p <= 6 (no generation with q < f < K').

### 1.4 The linear coefficients are the right ones for these counts [N], [H]

| p | 10^2 | 10^3 | 10^4 | 10^5 | 10^6 | 10^7 |
|---|---|---|---|---|---|---|
| (count - (2/3)p^{3/2})/p, as written | 2.653 | 3.265 | 3.426 | 3.476 | 3.493 | 3.497 |
| same, refined | 2.293 | 2.804 | 2.937 | 2.979 | 2.994 | 2.998 |

The slack ((7/2 or 3)p + (2/3)p^{3/2} - count) stays between about 6 sqrt(p) and 8.5 sqrt(p) at these p [N]. A
heuristic reason [H, not proved here]: in the inequalities of 1.1 only O(sqrt p) is lost (U(m) = m - O(sqrt m),
C = O(sqrt n), F(m) = (2 sqrt2/3) m^{3/2} - O(sqrt m)), so E(n) = 4n - O(sqrt n) (resp. 3n - O(sqrt n)) and the
total is (2/3)p^{3/2} + (7/2)p - O(sqrt p) (resp. + 3p - O(sqrt p)).

## 2. Claim 3 (exact counts)

[P] by hand:
- *F(m) = m R - binom(R+1,3), R = r_m:* r_i = j on the block T(j-1) < i <= T(j) of length j, so
  F(m) = sum_{j<R} j^2 + R (m - T(R-1)) = Rm + R(R-1)[(2R-1)/6 - R/2] = Rm - (R-1)R(R+1)/6.
- *= max_{j >= 0} g(j), g(j) = jm - (j^3-j)/6:* g(j+1) - g(j) = m - T(j), which is > 0 for j < R and <= 0 for
  j >= R; so the maximum is g(R) = mR - binom(R+1,3).
- *F(m) <= (2 sqrt2/3)(m+1/6)^{3/2}:* g(j) = j(m+1/6) - j^3/6 has its real maximum at j = sqrt(2(m+1/6)), with value
  (2/3) j (m+1/6) = (2 sqrt2/3)(m+1/6)^{3/2}.
- *Nonrecursive formula:* n_{j+1} = floor((n_j+1)/2) - 1 (floor of a floor), which is q for n = n_j; the recursion
  stops at n_j in {1, 2}, i.e. 2^{j+1} <= n+1 < 2^{j+2}, j = J = floor(log2(n+1)) - 1. The summand for generation
  j is (q+1) + F(K') - F(q) + U(K') + C with q = n_{j+1}, K' = n_j - 1. The refined C_j = h(n_j - 2) - h(n_{j+1}),
  h(m) = largest j with T(j) <= m, counts the triangular T(j) with n_{j+1} < T(j) <= n_j - 2, i.e. strictly between
  q and K' (n_j - 2 >= n_{j+1} for n_j >= 3).

[X] `code/counts.py`: the identity and the maximum (over all j >= 0 for m <= 20000, over r_m - 2..r_m + 2 for
20000 < m <= 10^6), and 243 F(m)^2 <= (6m+1)^3 (the squared form of the bound), for m = 0..10^6; the formula equals
the step counts and `construction(p)` as in 1.2. Table:

| p | as written | refined | CLAIM.md |
|---|---|---|---|
| 20 | 90 | 85 | 90 / 85 |
| 50 | 348 | 333 | 348 / 333 |
| 60 | 449 | 429 | 449 / 429 |
| 100 | 932 | 896 | 932 / 896 |
| 1000 | 24347 | 23886 | 24347 / 23886 |

## 3. Claim 4: is the triangular-front refinement correct?

### 3.1 Where properties (a), (b), (c) are used in PROOF.md

I read steps 3-5 to find every use:
- (a) at f_{n-1} supplies rho (m' of the first stage of layer n) and the g rows; (a) at K' supplies the dense output
  (step 4). The refinement does not touch (a): the claim "after layer n, (a) holds with f_n" is proved from the
  layers alone (Lemma 3 of LOWER), not from the free stages.
- (c) at the front f = f_{n-1} is used only in the paragraph "z != 0 in layer n", to perturb rho by theta eps.
  Layers start at fronts f_{n-1} in {q, ..., K'-1}: f_n reaches K' only at n = h' = K' + r_{K'} - 1, the last
  layer, because i + r_i - 1 increases strictly. So (c) is needed at q (the pool's divided difference) and at every
  f with q < f < K' that is reached, never at K'.
- (b) is used (i) in the free-stage paragraph to propagate (b) itself, and (ii) in step 5, for the linear second
  system (rho_s != 0 for all s, H3). Step 4 uses only (a) at K' (dense output); the next generation starts from a
  new pool, for which (a), (b), (c) are proved afresh ("(a), (b) are clear, and eps is the divided difference").
  The z != 0 argument does not use (b). So in step 4, (b) is never needed. Step 5 is unchanged by the refinement
  (its linear system keeps the free stage at every front, which CLAIM.md counts as "+ e").

### 3.2 (c) at a non-triangular front without a free stage [P]

Let q < f < K' and let n = f + r_f - 1 be the layer after which the front first equals f (f_n = f > f_{n-1}; this
is when #{i : i + r_i - 1 <= n} reaches f, and f > q). For f <= m <= n, layer m contains the stages
i = f_{m-1}+1, ..., m with f_{m-1} <= f-1, so it contains i = f, ..., m: m - f + 1 stages, of orders
min(i, K') >= f. In total 1 + 2 + ... + r_f = T(r_f) rows r_i of order >= f (layers f..n exist since f >= q+1).
Each r_i = z_i delta_{s_i} - m_i with z_i != 0 and m_i supported on earlier stages, so these rows are linearly
independent, and independent of delta_1 (stage 1 is not the last nonzero entry of any of them). Restricted to order
f, they are T(r_f) + 1 independent rows whose functionals lie in P_f^*, of dimension f+1. T(r_f) >= f, with equality
iff f is triangular. So for non-triangular f some nontrivial combination has functional 0; it is a nonzero vector,
i.e. a row eps != 0 of order f with functional 0. It is a row in the nonlinear sense: (R1) and (R2) are linear in
the row, and (R3) holds since every stage in the supports has v_s >= q+1 and 2(q+1) >= K'+1 >= f+1. This is (c) at f.
It is available after layer n, the same moment at which the as-written construction adds its free stage, and it is
used only in later layers.

### 3.3 (c) at a triangular front with one free stage [P]

Either free stage works:
- PROOF.md's free stage (generic m' of order f-1, new node x, nu'(1) = beta, nu'((t-x).) = -m' on P_{f-1}; g exists
  by (a) at f-1; z = beta + m'(C-x)^{-1}1 != 0 for all but one beta): its row r has order f and r_s = z != 0; an
  older row of order f with the functional nu' exists by (a) at f; the difference is nonzero at s.
- the note's evaluation stage (m' = 0, nu' = beta f(x), g the integral over [0,x] of order f-1, z = beta): stage
  error O(h^{f+1}) by Lemma 2, so (R3) holds; the difference of beta delta_s and an older row for beta f(x) is
  nonzero at s.
The free row has order f only, so it does not change the counts T(r_{f'}) at later fronts f' > f.

### 3.4 The z != 0 argument with these null rows [P]

The argument needs only some eps != 0 of order f_{n-1} with functional 0, supported on stages with distinct nodes:
then phi(x) = eps(C-x)^{-1}1 = sum_s eps_s/(c_s - x) is a nonzero rational function, and with
r'_u(C-x_u) = r'_{u-1}, r'_u 1 = 0 one gets z'_u = -phi(x_u)/prod_{f<v<u}(x_u - x_v); choosing x_u with
phi(x_u) != 0 and then theta outside finitely many values gives every z_u != 0. Nothing else about eps (support,
origin) is used. (The note's phrase "for distinct pool nodes" should read "for distinct nodes of the stages in the
support"; all nodes are distinct in the construction, so this is only wording.)

### 3.5 Conclusion on claim 4

With free stages only at triangular fronts q < f < K', properties (a) and (c) hold at every front where they are
used, (b) is not needed, and z != 0 holds as before. Step 5 is unchanged. So the refined construction gives explicit
methods of classical order p over Q (indeed over any field of characteristic 0, all choices outside proper algebraic
subsets) with the refined number of stages. PROOF.md's paragraph "Fewer auxiliary stages" is a correct but very
compressed version of this; 3.1-3.4 are the missing details. No gap found.

A remark that is not a gap: at a triangular front the T(r_f) + 1 rows have no null combination generically (their
functionals are independent: the builds below find a null space of dimension exactly T(r_f) - f at every front, 0 at
triangular ones [M]), so the free stage there is really needed by this argument.

### 4. Builds and order tests

`code/build.py` implements steps 2-5 literally, over Z/P or Q (own code; it does not use
`realization/nonlinear/build/` or `realization/checks/nonlinear/`): pool of q+1 stages Y(x); layers with the
functionals psi_n p_i and orders min(i, K'); m' = -(rho + theta eps_f) for the first stage of a layer and -r_{i-1}
otherwise; the z's of each layer computed first as affine functions of theta, then theta chosen; free stages and null
rows as in the variant:
- `written`: free stage (generic m') at every front q+1..K';
- `refined generic`: free stage (generic m') only at triangular q < f < K';
- `refined eval`: evaluation stage there instead (the note's version);
- non-triangular fronts in the refined variants: eps is computed as a null combination of delta_1 and the T(r_f)
  rows of 3.2.
Every Lemma 2 call checks z != 0, the row sum (node) and (R1) of the new row. At each front it asserts (a) (rank
f+1), that the layers f..f+r_f-1 contain exactly T(r_f) stage rows of order >= f, and that the null space of these
T(r_f) + 1 rows has dimension T(r_f) - f. In every layer it checks that z_u is affine in theta with exactly the
slope -phi(x_u)/prod(x_u - x_v) of PROOF.md, and that the slope is nonzero. For the written variant it also checks
(b) (the free row is nonzero at every stage of its generation). Step 5: rho = (row for psi) + random null row,
checked to have no zero entry (H3); then the stages of step 5 as printed.

Order tests (own code, `code/verify.py`; controls: RK4 gives order 4 with 9/9 failing trees of order 5, and order 2
after a change of a_32, a_31 that keeps the row sum):

**4.1 All rooted trees modulo P [M]** (`logs/trees_*.log`): for each of the three variants and p = 3..13, two
independent builds (seeds 0 and 7): every tree of order <= p holds, and all trees of order p+1 fail (e.g. 12486 of
12486 at p = 12, 32973 of 32973 at p = 13); the series test agrees. Stage counts equal the formula in all 66 builds.
Which mechanism gives (c) at the fronts q < f < K' of the refined builds (printed as "role"): an automatic null row
("auto", 3.2) at f = 2 for p = 9, 10, at f = 4 for p = 13, 14, at f = 4, 5 for p = 15, 16; a free stage at the
triangular f = 3 for p = 11..14. For p <= 8 no front lies strictly between q and K'.

**4.2 Power series modulo P [M]** (`logs/series_*.log`): y' = f(y) in dimension 3 with a random cubic plus random
multiples of 1/(1+y1+2y2) and 1/((1+y1+2y2)(1+y3)), two random systems: the first wrong power of h is h^{p+1} for
every p = 3..70 and p = 80, 100, in all three variants (stage counts 932 as written and 896 refined at p = 100,
equal to CLAIM.md); the stage count equals the formula in every build; changing two entries of the last row (row sum
kept) gives order 2 in every case. The slope formula for z'_u was checked for every stage of every layer that starts
at a front with a null row (e.g. 372 stages at p = 100); never a zero slope, never z = 0, never a failure of (b) in
the as-written variant (dense part and second system).

**4.3 Exact over Q [X]** (`logs/q_*.log`, spancheck): rational builds with small random choices; spancheck finds
"all rooted-tree conditions through order p hold over Q", the first failure at order p+1, and a failure at order 3
after a perturbation of a_{s1}, a_{s2} by +-1/7 (row sum kept). Done for p = 3..20 (refined, both kinds of free
stage) and p = 3..17 (as written), with stage counts equal to the formula in every case; at p = 20 the refined
method has 85 stages, CLAIM.md's table value (entries up to about 4000 characters; spancheck took tens of minutes for
the multi-megabyte files at p >= 17). The as-written run was stopped during p = 18 to free its core. The rational refined builds use the automatic null row at
p = 9, 10, 13..20 and the free stage at a triangular front at p = 11..14 and 17..20 (f = 3 or 6), so both mechanisms of 3.2 and 3.3 occur in
builds checked exactly over Q.
Some random rational choices fail genericity (two nodes equal, pi(1 - ct_s) = 0, or a zero entry of rho); the
builder stops at such a failure and retries with a new seed. Nothing else failed.

The builds confirm the refined count and order, but they cannot by themselves confirm the proof of claim 4, since
the plain construction without any free stages also works for random choices (`../../nonlinear/build/NOTES.md`,
Section 2, test of Theorems 1-3). They do confirm the mechanism: the T(r_f) count, the dimension of the null space,
and the slope formula.

## 5. Files

- `code/counts.py`: claims 1-3 (counts, identities, bounds), exact integers.
- `code/build.py`: the construction (as written and refined), over Z/P or Q.
- `code/verify.py`: tree test and power-series test modulo P.
- `code/run.py`, `code/qrun.py`, `code/construction_cmp.py`: drivers (modulo P; over Q with spancheck;
  `construction(p)` for large p).
- `logs/`: all logs (home paths replaced by ~).
- `methods/`: the rational methods for p = 3..12, three variants (850 KB; headers give the source and the seed;
  exact, so residual 0). The larger rational files (p >= 13, 0.15-4 MB each) stay on the workstation in
  `~/rk_cgpt_count_bound_b/qmethods/`; `build_method(p, variant, freekind, Q(seed, H))` regenerates each one from the
  seed and H in its header. None of these methods is a record (for
  example 85 stages at order 20, against 47 known).
- `NOTES.md`: how to reproduce.
