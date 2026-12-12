# Two cheap diagnostics for the asymptotic constants 0.236 and 0.667

Checked twice (checks/constants_diag_a, checks/constants_diag_b); corrections applied 2026-12-12.

Date: 2026-12-11. One AI agent. Not peer reviewed. Written as the work went on. Two independent checks:
`../checks/constants_diag_a/CHECK.md` (check A: rules, arguments, own minimization) and `../checks/constants_diag_b/CHECK.md`
(check B: own count, own minimization, own verifier for Diagnostic 2). Their numbered corrections are cited as A-n and B-n; all were
applied on 2026-12-12 by a separate agent (the author's context was full).

Labels: [P] proved (argument given here or quoted as proved); [X] exact integer computation; [M] exact computation modulo
the prime P = 2147483579; [N] numerical; [H] hypothesis or heuristic reading of data; [Q] quoted (place given).

**Notation.** S(p) = least number of stages of an explicit RK method of order p; S_lb(p) = the lower bound produced by a
count. d_k = dim F_k (columns of words of length <= k whose polynomial is 0, at one end); g_k = d_(k+1) - d_k.
N(g,h) = the largest k that the event model of `../growth13/count13.py` allows when g_k = g and g_(k+1) = h (the count
of [G13] = `../growth13/NOTES.md`, Section 2). kappa = b - 1, x = dim U_k(s) as in [G13] and `../h1_lemmaIprime/NOTES.md`.
"F_(k+2) exhausted at s" = no alpha and no beta after s. In Diagnostic 2, N(k) = least number of stages of a system
admissible at k (one end; `../game_search2/NOTES.md`), N_pipe(k) = the pipeline's count (best layer sequence with the last 5
orders optimized, `opt(k, 5)` of `../quadratic/construct/layers_opt.py`; an upper bound for the best layer sequence, B-2), N1(k) = the plain pipeline of Theorem 1 of `../quadratic/construct/NOTES.md`.
Theorem 1 of `../superlinear/PROOF.md` is called "Thm 1" below: k+1 <= (g+h)^2 + 3(g+h) + 1 for (g,h) = (g_k, g_(k+1)).

## Summary

**Diagnostic 1 (lower constant).** In every scenario, from the proved rules to an idealized cap x <= 0 at every state
with no alpha left, the leading constant of the count is **a = 1/(3 sqrt 2) = 0.2357** [P: Section 1.4, from check A's
explicit family, A-4 to A-6]. This is exactly the constant of Thm 1 alone. Fits of S_lb(p) = a p^(3/2) + b p + c over the
ranges [500, 2000], [1000, 5000] and [2000, 5000] give a = 0.2350 to 0.2363 in all scenarios except blkhalf (0.2351 to
0.2357 with an extra p^(1/2) term on [1000, 5000]; on [1000, 2000] alone, check B gets 0.2354 to 0.2374), and a = 0.2357
for Thm 1 alone (control) [X for the counts, N for the fits; B-6]. The caps change only the linear coefficient b:
1.06 (proved rules), 1.13 (Theorem 11 for every kappa), 1.26 (H1), 1.28 (x <= kappa, and also x <= 0), 1.99 (x <= 0 as
soon as no alpha is left). So the user's expectation is confirmed: local caps on states where F_(k+2) is exhausted cannot
change the lower constant of this count. This is [P] for **every** choice of caps >= 0 at states with no alpha left (A-6;
Section 1.4): such caps cannot change the count's constant, because the most restrictive of them (cap0F) still allows a
family of event sequences with N(g,h) >= 2g^2 + 2gh - 8g - h + 3 for all g >= 4, h >= 3, and L1 alone gives
N(g,h) <= 2g^2 + 2gh + 3g + 2h + 1. The count itself is N(g,h) = 2g^2 + 2gh + (linear) exactly on 10 <= g, h, g+h <= 80
[X, both checks reproduce the closed forms], and at g = h this is (2g)^2 + O(g), which equals Thm 1's
(g+h)^2 to leading order. The quadratic part comes from L1 (an exact block has at most 2 kappa + 1 new stages) and from
the count's freedom to move the descent of kappa in front of the last beta (or the last alpha), where no terminal cap
applies. A hypothetical block rule "at most kappa + 1 new stages per exact block" (not proved, illustration only) gives
N = g^2 + gh + h - 1 and a = 0.3335 = sqrt 2 * 0.2357 [X for the count]. This concerns the count, i.e. what these rules
can prove, not S(p).

A side result: new lower bounds for orders 101..5000. The count programs of `../growth13/bounds13.py` use N(g,h) only for
g + h <= 12, so for large p their bound is Thm 1 plus a constant. With the table extended to g + h <= 80, the bounds
are larger, and with Theorem 11 for every kappa (scenario thm11, proved for every kappa: Corollary 12 (a) of
`../h1_lemmaIprime/NOTES.md`, FINDINGS 205) they are larger than the current extension (stored12) **from order 110 on**:
397, 403, 407 at orders 110-112 instead of 396, 401, 406 (A-2); 891 at 200, 3198 at 500 (stored12: 3002), 8585 at 1000
(7820), 23336 at 2000 (21450), 88965 at 5000 (83712). [X from proved rules; P for the rules] (A-1): check A showed that
every rule used holds for every pair (g,h) and every order with 2(k+1) <= p, and reproduced the bounds at every order
20..5000 with its own minimization; check B reproduced the count table at all 3003 pairs g + h <= 80 and the bounds at every
order 20..5000 with its own programs. With every pair outside g + h <= 80 forbidden instead of allowed, the bounds are the
same at every order 20..5000, so they are exactly the bounds of the infinite table (B-3). The values are in
`lower_bounds_thm11_101_5000.txt`. (The "stored" caps, kappa = 2, 3 only, give 3182 at 500 and 8527 at 1000; they equal
stored12 up to order 265.)

**Diagnostic 2 (upper constant).** The warm-started beam (B = 20, macro layers of length 2-6) was run at k = 22, 23, 25-28,
30, 31, 33, 34, 36, 38, 40 (24 and 29 were done before; 32, 35, 37, 39 are prefixes of longer runs) (Section 2). [M]
counts: the beam needs 14-20 fewer stages than the pipeline at k = 20-40 (255 against 271 at k = 40; the pipeline counts
are those of `../quadratic/construct/`, under generic independence, A-12, B-2); the difference N_pipe - N_best grew by
about 0.6 per degree up to k = 32 (6 at k = 8, 20 at k = 32), stayed at 20 for k = 32-36 and fell to 16 at k = 39, 40
(A-7, A-8). The per-degree increments of the beam are close to the pipeline's (7, 8, 9 per degree at k = 20-36; over
k = 21..36 they sum to 128 against 133, A-9), and the number of stages per order in the middle of the runs at k = 31, 36,
38 follows c_j = (1.41 +- 0.1) sqrt(j) - 0.4, against sqrt(2j) for the pipeline; the run at k = 40 is an exception, with
slope 1.64-1.73 (A-10). **[H] On k <= 40 these data neither show nor exclude a constant below 0.943** (A-8). By the
criterion of 2.3, a rise of 0.58 per degree at k of about 20 corresponds to a constant near 0.86 (A-7); only the plateau at
k = 32-36 and the decline at k = 37-40, where the beam is limited near its target, point the other way; and on k <= 40 a
change of 0.1 in the constant cannot be separated from a change of about 0.7-0.9 in the linear coefficient (A-8). Of the
saving of 15-20 stages, the 15-stage opening accounts for 6-8 (k = 8-10); the other 8-12 accrued between k = 10 and 32
(A-11). The comparison is biased in two ways: N_best mixes search efforts (B = 120 at k = 14, 16; B = 60 at k = 11, 12, 15,
26; B = 20 elsewhere), and with fixed B the beam's effort relative to the size of the search space falls as k grows, which
by itself would make its advantage stop growing (A-12). Three-parameter fits a k^(3/2) + b k + c over k <= 40 are unstable
(a = 0.93 to 1.70 for the beam depending on the range and on N_dir or N_best; the pipeline's own values give 0.91 to 0.98
on the same ranges), so they cannot decide the constant. Wider beam (B = 60) and longer layers (lengths up to 8) at
k = 26, 30 change the count by -1, +2 and 0 stages.

## 1. Diagnostic 1: the lower constant from the count with caps

### 1.1 Programs and their validity for large p

- `count_big.py`: the event model of `count13.make` with an exact reduction of the state (fields whose exact value can no
  longer change any rule are capped: run0 at 2; bused at 1 once X = 1; while X = 0 the rows are stored as (alphas, other
  rows), capped above every threshold of the rules). `test_big.py`: equal to `count13.make` for all g, h >= 1 with
  g + h <= 12 under nine rule sets (no rules; ALL; ALL with caps kappa(kappa+1), 2 kappa, kappa; caps with beta later;
  two row bounds; the control set of [G13]) [X]. The worst sequences of [G13] for (2,4), (3,3), (3,2), (4,2) are
  reproduced.
- `count_big.cpp`: a C++ port of `count_big.py` for large tables. `test_cpp.py`: equal to `count_big.py` for all
  g + h <= 18 in all nine scenarios below [X]. Cost: 4.1 million states at g + h <= 40 (1.6 s); about 30 s and 2.2 GB
  for the table g + h <= 80.
- `bounds_big.py`: the stage bound of `bounds13.py` (same N = min(count table, N1, N2 of `count10.py`), same special
  rules (2,2) for k >= 8, (2,3) for k >= 13, same Thm 1 condition, same floors d_9 >= 14, d_10 >= 17), with three
  changes:
  1. **Hard-coded limit found in `bounds13.py`:** the increments g_k range over 2..12 only (`range(2, 13)` in `fwd`,
     `bwd`). This is not a valid restriction for large p (the least increments grow like sqrt(k)/2; at p = 5000 they
     are about 25). Up to p = 100 it does no harm (control 1 below). In fact it is provably harmless up to order 481
     (A-3): with the table of `bounds13` (count and N1, N2 only for g + h <= 12), an increment above 12 can be replaced by
     12 without breaking any condition as long as k + 1 <= 14^2 + 3*14 + 1 = 239, so `bounds13` is exact for d_K with
     K <= 240, i.e. orders up to 481 [P, check A]; the first difference is at d_242 [X, check A `gmax12.py`].
     `bounds_big.py` uses 2..GMAX with GMAX = 4 sqrt(KMAX) + 20 (220 for KMAX = 2500); GMAX = 120 and 200 give the same
     bounds (control 4); GMAX >= 79 is provably enough for the S = 80 table and k <= 6000 [P, check B Section 2].
  2. **Table range:** `bounds13.table` computes N(g,h) only for g + h <= 12 (and N1, N2 cover only g + h <= 12 and g <= 6);
     every other pair is allowed if Thm 1 allows it. This is valid but means that for large p the count adds nothing
     to Thm 1 except near the start (stored12 - thm1only = 333 at p = 500, 1000, 2000, 5000 [X, both checks]).
     `bounds_big.py` uses the C++ table for all g + h <= S (S = 80). Pairs with g + h > S are still treated as "allowed by
     the count" (valid); I checked that the optimal path to d_2500 uses no such pair in any scenario. Stronger (B-3):
     with every pair outside g + h <= 80 forbidden (an upper bound for the value with any larger table) the bounds are
     identical to those with such pairs allowed (a lower bound) at every order 20..5000 in all nine scenarios, so the
     S = 80 values are exactly the bounds of the infinite table at these orders [X + P, check B]; no path check is needed.
     With the table cut at g + h <= 40 or 60 the bound changes from order 2118 or 4326 on (check B; check A finds the
     cut at 40 harmless up to order 1985 in thm11 and 2117 in stored), so the large table is needed.
  3. The minimization is exact without the 40-element truncation of `fwd`: sets of values up to degree 10 (where the
     floors act), then the least value per last increment. Since k <= q, min(k, p-k) = k, so one pass gives d_K for all
     K <= 2500 and S_lb(p) for all p <= 5000.
  No other hard-coded limit: `count13.py` has none on g, h (only the recursion limit); the rules of [G13] Section 2 are
  stated there for every pair (g,h) and every k with 2(k+1) <= p (L4 needs k >= 6, abr k >= 3). Check A (its Section 1.2)
  went through every rule and its source and confirms [P] that each holds for every pair (g,h) and every degree k with
  k >= 6 and 2(k+1) <= p, including the caps x <= kappa(kappa+1) for every kappa (Theorem 11 is proved for every gap b);
  the conditions k >= 6 never bind in the stage bound, since the least N of any pair is 8. Check A also confirmed by hand
  that the state reduction of `count_big` is exact.
- Cross-checks of the count [X]: C++ = Python `count_big` for all g + h <= 24 in all nine scenarios and for g + h <= 40 in
  stored and thm11 (check A); an independent count of check B (`ref_count.py`, `own_count.cpp`, written from the rule
  lists) equals the tables in `res1/` at all 3003 pairs g, h >= 2, g + h <= 80 in all nine scenarios, blkhalf included.
- Controls (`control.py`, laptop, 37 s) [X]:
  1. the table of `bounds13` (g + h <= 12, caps of FINDINGS 205) reproduces `figures/lower_bounds.txt` at every order
     20..100, and so does `bounds13.fwd` itself without the max with the stored table;
  2. the extended table (g, h <= 16) and GMAX = 60 give the same values at orders 20..100;
  3. Thm 1 alone (growth >= 2, d_5 >= 5) reproduces the row "with Theorem 1" of `../superlinear/PROOF.md`: 139, 199,
     267, 699, 2669, 7487 at p = 60, 80, 100, 200, 500, 1000;
  4. GMAX = 120 and 200 give the same bounds up to p = 1000.

### 1.2 Scenarios

All scenarios use the rules ALL of [G13] (last, m2, m3, l45, fxi, abr, with L1-L4 and (a)-(c)) and differ in the caps
on the number x of new stages still to come at a state with no alpha left:

| name | rule | status |
|---|---|---|
| thm1only | Thm 1, growth >= 2, d_5 >= 5 only (control) | [P] |
| stored12 | ALL + caps x <= 6 (kappa = 2), x <= 12 (kappa = 3) at exhausted states, table only g + h <= 12, as coded in `bounds13.py` | [P] (FINDINGS 173, 205) |
| none | ALL, no cap (rules of FINDINGS 173), table g + h <= 80 | [P] |
| **stored = (0)** | as stored12, table g + h <= 80 | [P] |
| **thm11 = (a)** | x <= kappa(kappa+1) for every kappa at exhausted states (Theorem 11, Corollary 12(a)) | [P] (FINDINGS 205) |
| **H1 = (b)** | x <= 2 kappa for every kappa at exhausted states | [H] |
| **capk = (c)** | x <= kappa at exhausted states (idealized) | [H], idealized |
| cap0 | x <= 0 at exhausted states (extreme of (c)) | idealized |
| capkF | x <= kappa at every state with no alpha left (beta may come) | idealized |
| cap0F | x <= 0 at every state with no alpha left | idealized, extreme |
| blkhalf | as stored, but an exact block has at most kappa + 1 new stages (X != 0), kappa (X = 0), instead of 2 kappa + 1, 2 kappa | not proved; illustration only |

### 1.3 Results [X for the bounds; fits N]

S_lb(p) from `bounds_big.py` (S = 80, KMAX = 2500), fits S_lb(p) = a p^(3/2) + b p + c by least squares over all
orders in the range (`summary1.py res1`; `analyze.py` for d_K fits and paths):

| scenario | p=100 | p=200 | p=300 | p=500 | p=1000 | p=2000 | p=5000 | a [500,2000] | a [1000,5000] | a [2000,5000] | a with p^(1/2) term, [1000,5000] | b [1000,5000] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| thm1only | 267 | 699 | 1257 | 2669 | 7487 | 21117 | 83379 | 0.2356 | 0.2357 | 0.2357 | 0.2357 | 0.004 |
| stored12 | 351 | 890 | 1552 | 3002 | 7820 | 21450 | 83712 | 0.2356 | 0.2357 | 0.2357 | 0.2357 | 0.004 |
| none | 349 | 882 | 1544 | 3162 | 8493 | 23149 | 88436 | 0.2354 | 0.2355 | 0.2355 | 0.2355 | 1.033 |
| **stored (0)** | 351 | 890 | 1556 | 3182 | 8527 | 23199 | 88524 | 0.2350 | 0.2353 | 0.2353 | 0.2355 | 1.060 |
| **thm11 (a)** | 351 | 891 | 1562 | 3198 | 8585 | 23336 | 88965 | 0.2357 | 0.2357 | 0.2355 | 0.2352 | 1.132 |
| **H1 (b)** | 357 | 913 | 1598 | 3256 | 8712 | 23586 | 89605 | 0.2356 | 0.2356 | 0.2355 | 0.2351 | 1.261 |
| **capk (c)** | 362 | 921 | 1608 | 3269 | 8733 | 23615 | 89653 | 0.2354 | 0.2355 | 0.2355 | 0.2351 | 1.275 |
| cap0 | 362 | 921 | 1608 | 3269 | 8733 | 23615 | 89653 | 0.2354 | 0.2355 | 0.2355 | 0.2351 | 1.275 |
| capkF | 409 | 1033 | 1785 | 3588 | 9391 | 25010 | 93221 | 0.2363 | 0.2359 | 0.2358 | 0.2356 | 1.976 |
| cap0F | 416 | 1042 | 1796 | 3602 | 9412 | 25040 | 93270 | 0.2360 | 0.2358 | 0.2357 | 0.2356 | 1.990 |
| blkhalf (not proved) | 388 | 1052 | 1898 | 4012 | 11125 | 30994 | 120860 | 0.3338 | 0.3336 | 0.3335 | 0.3333 | 0.592 |

1/(3 sqrt 2) = 0.23570. The fits of d_K = al K^(3/2) + be K + ga over K in [500, 2500] give al = 0.3327 to 0.3335 in all
scenarios except blkhalf (al/sqrt 2 = 0.2353 to 0.2358); for blkhalf al/sqrt 2 = 0.3335. The spread of a between fit
ranges (about +-0.0005) is the resolution of these fits; no scenario differs from 0.2357 by more than that, while the
scenarios differ by up to 2.0 p in the linear term. On the shorter range [1000, 2000], check B gets a = 0.2354 to 0.2374
(within 0.0017 of 0.2357), and four-parameter fits on that range alone are unstable (B-6). Both checks reproduced the
fitted a and b of this table to the printed digits [N].

Values at p = 100 agree with `figures/lower_bounds.txt` for (0) and (a) (351), as they must. The scenarios (b) and (c)
give 357 and 362 at p = 100; (b) reproduces the H1 value of `../growth14/NOTES.md` (357 at 100) [X].

**New bounds from the extended table [X from proved rules; P for the rules; checked twice] (A-1, A-2, B-3):** "stored"
(the rules of the stored table, table g + h <= 80) equals "stored12" at every order up to 265 and is larger at all 4735
orders 266..5000 (gains 4 at p = 300, 180 at 500, 707 at 1000). Theorem 11 for every kappa (scenario (a), proved for every
kappa, FINDINGS 205) gives larger bounds than stored12 **from order 110 on**: 397, 403, 407 at orders 110-112 (stored12 and
stored: 396, 401, 406), at 83 of the orders <= 265 in all, and 3198 at 500, 8585 at 1000 (A-2) [X]. Since thm11 rests on
the same checked statements as "stored", the thm11 values are the ones to record, from order 101 on (A-2); for orders
<= 100 they equal `figures/lower_bounds.txt`. A header for new rows of that file should say "caps x <= kappa(kappa+1) for
every kappa" (A-2). The condition stated here before (the rules of [G13] Section 2 hold for every pair (g,h)) is met:
check A verified it rule by rule (Section 1.1 above). Both checks reproduced the bounds at every order 20..5000 in stored,
thm11 and stored12 (check A also in none; check B the 1.3 table in all scenarios), check A by its own minimization from the
C++ table, check B by its own count and minimization (`../checks/constants_diag_b/results/S_lb_scenarios.txt`). The table
range is exact (B-3, Section 1.1). Check A cross-checked the C++ count only up to g + h = 40 (enough for orders <= 1985)
and asked that higher orders wait for the second count; check B's count agrees at every pair g + h <= 80. Values for p = 101..5000: `lower_bounds_thm11_101_5000.txt` (copied from
`res1/thm11_S80_K2500.json`; equal to check B's thm11 column at every order 20..5000).

### 1.4 Why the constant does not move: the shape of N(g,h)

`nfit.py`: least-squares fit of N(g,h) = A g^2 + B gh + C h^2 + D g + E h + F on the 1891 pairs 10 <= g, h, g + h <= 80;
in every scenario the fit is exact (largest residual 0) [X; reproduced on every pair by both checks]. The closed forms
below are [X] only on that range; their quadratic part 2g^2 + 2gh is [P] for all g >= 4, h >= 3 in every scenario with
caps only at states with no alpha left (A-6; the family and the L1 bound below):

| scenario | N(g,h) for 10 <= g, h, g+h <= 80 | N(g,g) |
|---|---|---|
| none | 2g^2 + 2gh - 2g + h - 5 | 4g^2 - g - 5 |
| stored (0) | 2g^2 + 2gh - 2g + h - 7 | 4g^2 - g - 7 |
| thm11 (a) | 2g^2 + 2gh - 3g + h - 3 | 4g^2 - 2g - 3 |
| H1 (b) | 2g^2 + 2gh - 4g + h - 3 | 4g^2 - 3g - 3 |
| capk (c), cap0 | 2g^2 + 2gh - 4g + h - 4 | 4g^2 - 3g - 4 |
| capkF, cap0F | 2g^2 + 2gh - 8g - h + 4 (resp. + 3) | 4g^2 - 9g + 4 |
| blkhalf (not proved) | g^2 + gh + h - 1 | 2g^2 + g - 1 |
| Thm 1 (for comparison) | allows k + 1 <= (g+h)^2 + 3(g+h) + 1 | 4g^2 + 6g + 1 |

For small g the count is linear in h or constant (N(2,h) = 5h - 2 for (0), thm11 and none, h = 2..78; N(2,h) = 6 for
capkF, h = 2..78; N(2,h) = 5 for cap0F, h = 3..78, but N(2,2) = 4 for cap0F [X, both checks; B-4]), so it rules out the
alternating increments (2, s, 2, s, ...) that Thm 1 alone allows (they are the least sequences of thm1only and
stored12 at large k: pairs (g_k, g_(k+1)) = (29, 2) and (2, 29) alternate near k = 1000). With the count, the least
sequences have g_k = g_(k+1), about sqrt(k)/2 (pairs (16,16) at k = 1000, (25,25) at k = 2400 in scenario (0); (17,17),
(26,26) for capkF) [X]. All these pairs are taken from the least sequence for d_2500 (check A, Section 1.3).

The worst event sequences (`count_big.make(trace=True)`, (g,h) = (8,8)) show where the quadratic part comes from:

    stored: A+ B+ r+ A+ B+ r+x2 A+ r+x6 A+ r+x8 ... A+ r+x16 B+ r+x16 (6 times) rd r+x15 rd r+x13 rd r+x11 rd r+x9 rd [<=12*]
    cap0:   ... the same ascent and betas ... rd r+x15 rd r+x13 ... rd r+x3 B+ [<=0*]
    cap0F:  A+ B+x2 A+ r+x3 A+ r+x6 ... A+ r+x14 B+ r+x14 (5 times) rd r+x13 ... rd r+ A0 r+ B0

Each alpha raises kappa by one (ascent, blocks 2, 4, ..., 2g: about g^2 new stages), each beta starts a new block at
kappa = g (2gh), and the down stages lower kappa one by one with blocks 2 kappa + 1 (descent, about g^2). A cap at
exhausted states only bounds what comes after the last alpha and the last beta; the count then puts the descent before
the last beta (cap0) or before an old last alpha "A0" (cap0F), and loses only O(g). So no cap of this kind can touch
the term 2g^2 + 2gh [P for every choice of caps >= 0 at states with no alpha left, by the argument below; A-6].

**Argument [P] (from check A, Sections 2.1-2.3; replaces the earlier sketch, A-4 to A-6).** (i) Explicit family (A-4).
For g >= 4, h >= 3 the event sequence

    A+ B+ B+ | A+ r+ r+ r+ | for j = 3..g-1: A+ (r+)^(2j) | (h-3) times: B+ (r+)^(2(g-1)) | for j = g-2 down to 0: rd (r+)^(2j+1) | A0 r+ B0

satisfies every rule (check A verifies it rule by rule: (a), (b), (c), L1-L4, last, m2 with Lemma 6', m3, l45, fxi, abr);
one alpha is left until the final A0, after which kappa = 0, so no cap at states with no alpha left and no l45 applies.
Its value is 3 + 4 + (g^2 - 9) + (h - 3)(2g - 1) + (g - 1)^2 + 1 = 2g^2 + 2gh - 8g - h + 3. Hence in every scenario
whose only extra rules are caps >= 0 at states with no alpha left (stored, thm11, H1, capk, cap0, capkF, cap0F, none, and
any other such choice), N(g,h) >= 2g^2 + 2gh - 8g - h + 3 for g >= 4, h >= 3 [P]. The cap0F table equals this value at
all 2775 pairs 4 <= g, 3 <= h, g + h <= 80, so it is the worst sequence of cap0F, and every other table is >= it [X, check
A `family.py`, which replays the family against its own encoding of the rules, with three negative controls]. Check B
verified exactly that N(g,g) >= 4g^2 - c g on every g <= 40 (all pairs 10 <= g, h, g + h <= 80 follow the closed forms)
[X, check B Section 3]; the family now covers all g.
(ii) Constant of the count (A-5). Let G(k) be the least G >= 4 with 4G^2 - 9G + 3 >= k (G(k) <= sqrt(k)/2 + 3) and take
g_k = G(k), which is nondecreasing, so every pair is (G, G) or (G, G+1). The family gives N(G, G) >= 4G^2 - 9G + 3 >= k
and N(G, G+1) >= 4G^2 - 7G + 2 >= k; Theorem 1 allows both (4G^2 + 6G + 1 >= k + 1); N1, N2 are infinite for
g + h > 12 and never lower the count for g + h <= 12, so the min with them does not matter; the special rules and floors
concern g = 2 and degrees <= 10. So d_K <= 5 + sum_(k<K) G(k) = K^(3/2)/3 + O(K) is allowed by the count, and
S_lb(p) <= p^(3/2)/(3 sqrt 2) + O(p). (iii) Thm 1 is part of every scenario and gives S_lb(p) >= p^(3/2)/(3 sqrt 2) - O(p)
(Corollary 2 of `../superlinear/PROOF.md`). Hence the count's constant is exactly 1/(3 sqrt 2) in every scenario with caps
only at states with no alpha left [P] (A-6), in particular in every scenario of the table except blkhalf. The fits of 1.3
are consistent with this [N].
(iv) Upper bound from L1 alone (check A Section 2.3). New stages are new alphas (<= g), new betas (<= h) and new rhos in
exact blocks of at most 2 kappa + 1 new stages each; summing over blocks with all rises first and all falls last gives
N(g,h) <= 2g^2 + 2gh + 3g + 2h + 1 in every scenario [P] (checked against the C++ counts without flags and with all rules at
all 2415 pairs g + h <= 70 [X, check A]). With (i): N(g,h) = 2g^2 + 2gh + O(g + h) for all g >= 4, h >= 3 [P].

**What would move the constant [H, from the count].** If the count had N(g,h) = A g^2 + B gh + ... with A + B < 4 and
constant increments were still optimal, the constant would be 0.2357 * 2/sqrt(A + B). blkhalf (A + B = 2) gives
0.3335 = 0.2357 sqrt 2, as this predicts [X]. So the place to look for a better lower constant in this framework is
not the terminal caps but (i) the block bound L1 (2 kappa + 1 new stages per exact block, kappa up to g) or (ii) a bound
on how many blocks can occur at high kappa (the count allows h blocks at kappa = g plus a full ascent and descent).
By (i) and (iv) of the argument above, within this count the quadratic part can only change through such statements
[P, check A Section 2.3]; whether such statements are true is not tested here.

### 1.5 Files and commands (Diagnostic 1)

- `count_big.py`, `test_big.py` (laptop, 90 s; most of it is `count13` itself), `count_big.cpp`, `test_cpp.py BIN 18`
  (laptop, 10 s), `bounds_big.py`, `control.py` (laptop, 37 s), `analyze.py`, `nfit.py`, `summary1.py`.
- `lower_bounds_thm11_101_5000.txt`: the thm11 bounds for p = 101..5000 (from `res1/thm11_S80_K2500.json`), with a header
  giving the rules, the program and the two checks.
- Workstation: `g++ -O2 -std=c++17 -o count_big count_big.cpp -lpthread`, then
  `python3 -B bounds_big.py SCEN 80 2500 res/SCEN_S80_K2500.json 0 ./count_big` (about 50 s and 2.2 GB per scenario,
  one core). Results copied to `res1/` (JSON: table, d_K from d_5 = 5 and 7, S_lb(p) for p = 20..5000, the optimal path).

## 2. Diagnostic 2: the warm-started one-end game against the pipeline

### 2.1 What was run

- Code: `game/` = copies of the workstation versions of `../game_search2/search2.py`, `warm.py`, `transfer.py` and of
  `../game_search/env.py`, `linalg.py` (unchanged; the workstation `env.py` lacks one line of the committed version,
  `_tables(k)` in `verify` for systems loaded from JSON, which is not used here). `game/launch.sh` runs
  `warm.py opening/op20.json K 20 1 1.0 1,2,3 -1 2 1 1` with GS_MACRO = 2,3,4,5,6 (the settings of the k = 29 run of
  FINDINGS 198), one core, single thread, systemd scope with MemoryMax = 16G.
- Runs (all from the exact 15-stage opening transferred modulo P = 2147483579, seed 1, B = 20): k = 22, 23, 25, 26, 27,
  28, 30, 31, 33, 34, 36, 38, 40. Time grows like k^6 (k = 22: 20 min; 30: 106 min; 36: 4.7 h; 38: 6.6 h; 40: 8.9 h);
  memory at most 2.1 GB (k = 40). Not run: k >= 41 (k = 42 would take about 12 h, k = 45 about 18 h). Sensitivity runs: k = 26 with B = 60; k = 26 and 30 with GS_MACRO = 2,...,8.
- Every system was verified by `env.verify` from (A, C, eta) alone: dim E_k = number of stages, admissible at k,
  A eta = C eta (lines "verify" in `res2/*.log`) [M]. Check B's own verifier (written from the definition, with positive
  and negative controls) confirms all 16 systems of `res2/` and all 42 of `../game_search2/res/w*.json`, including the
  stored d-sequences [M].
- `diag2.py` builds the table: N_dir(k) = best run at k; N_pre(k) = least d_k + k + 1 over the d-sequences of runs at
  K >= k (a system admissible at K is admissible at every k <= K with dim E_k = d_k + k + 1, `../growth_measure/NOTES.md`,
  Status [Q]); N_best = min. Sources: `../game_search2/res/` (FINDINGS 198) and `res2/` (this note). The search effort
  is not the same at every k (A-12): N_dir comes from runs with B = 120 at k = 14, 16, B = 60 at k = 11, 12, 15, 26, and
  B = 20 elsewhere (sources printed by `diag2.py`).
- Pipeline: N_pipe(k) = count of the best layer sequence with the last 5 orders optimized after a plain pipeline
  (`opt(k, 5)` of `../quadratic/construct/layers_opt.py`, the setting of its `sequences.json`, which gives k <= 30;
  k = 31-45 computed with the same function, `pipe_counts.py`, file `pipe_counts.json`). In general this is only an upper
  bound for the best layer sequence (B-2); the complete search gives the same count for k <= 16 [Q:
  `../quadratic/construct/NOTES.md` Section 3] and, by check B, at k = 19..23 and 25..35. These are counts under generic
  independence of the functionals, which was confirmed for the stored sequences, k <= 30, in `../quadratic/construct/`,
  and not for k = 31..45 (A-12); N1(k) = plain pipeline of Theorem 1 there [P] (check B reproduces N1 for k = 4..45). Both
  grow like (2 sqrt 2 / 3) k^(3/2) = 0.943 k^(3/2), with about sqrt(2k) stages per order.

### 2.2 Table [M for N; pipeline as above]

Check B reproduced every entry of the columns N_dir, N_pre, N_best, N_pipe and N_pipe - N_best at k = 8..40 from the
recomputed d-sequences of the verified systems; check A reproduced the table with `diag2.py`.

| k | N_dir | N_pre | N_best | N_pipe | N1 | N_pipe - N_best | increment of N_best | increment of N_pipe |
|---|---|---|---|---|---|---|---|---|
| 8 | 20 | 20 | 20 | 26 | 29 | 6 | - | 6 |
| 9 | 24 | 24 | 24 | 31 | 33 | 7 | 4 | 5 |
| 10 | 28 | 28 | 28 | 36 | 37 | 8 | 4 | 5 |
| 11 | 33 | 32 | 32 | 41 | 46 | 9 | 4 | 5 |
| 12 | 38 | 37 | 37 | 47 | 51 | 10 | 5 | 6 |
| 13 | 43 | 43 | 43 | 53 | 56 | 10 | 6 | 6 |
| 14 | 48 | 48 | 48 | 59 | 61 | 11 | 5 | 6 |
| 15 | 54 | 53 | 53 | 65 | 66 | 12 | 5 | 6 |
| 16 | 59 | 58 | 58 | 71 | 77 | 13 | 5 | 6 |
| 17 | 66 | 65 | 65 | 78 | 83 | 13 | 7 | 7 |
| 18 | 72 | 72 | 72 | 85 | 89 | 13 | 7 | 7 |
| 19 | 79 | 78 | 78 | 92 | 95 | 14 | 6 | 7 |
| 20 | 85 | 84 | 84 | 99 | 101 | 15 | 6 | 7 |
| 21 | 93 | 92 | 92 | 106 | 107 | 14 | 8 | 7 |
| 22 | 100 | 99 | 99 | 113 | 120 | 14 | 7 | 7 |
| 23 | 106 | 106 | 106 | 121 | 127 | 15 | 7 | 8 |
| 24 | 114 | 113 | 113 | 129 | 134 | 16 | 7 | 8 |
| 25 | 123 | 120 | 120 | 137 | 141 | 17 | 7 | 8 |
| 26 | 128 (B = 60; 129 with B = 20) | 127 | 127 | 145 | 148 | 18 | 7 | 8 |
| 27 | 135 | 135 | 135 | 153 | 155 | 18 | 8 | 8 |
| 28 | 146 | 144 | 144 | 161 | 162 | 17 | 9 | 8 |
| 29 | 152 | 152 | 152 | 169 | 177 | 17 | 8 | 8 |
| 30 | 162 | 160 | 160 | 178 | 185 | 18 | 8 | 9 |
| 31 | 170 | 168 | 168 | 187 | 193 | 19 | 8 | 9 |
| 32 | - | 176 | 176 | 196 | 201 | 20 | 8 | 9 |
| 33 | 185 | 185 | 185 | 205 | 209 | 20 | 9 | 9 |
| 34 | 196 | 194 | 194 | 214 | 217 | 20 | 9 | 9 |
| 35 | - | 203 | 203 | 223 | 225 | 20 | 9 | 9 |
| 36 | 212 | 212 | 212 | 232 | 233 | 20 | 9 | 9 |
| 37 | - | 223 | 223 | 241 | 250 | 18 | 11 | 9 |
| 38 | 234 | 234 | 234 | 251 | 259 | 17 | 11 | 10 |
| 39 | - | 245 | 245 | 261 | 268 | 16 | 11 | 10 |
| 40 | 255 | 255 | 255 | 271 | 277 | 16 | 10 | 10 |

The values at k <= 21 and 24, 29 are those of FINDINGS 198 or prefixes of its runs (several N_pre values one below
N_dir: the prefix of a longer run beats the run at k, because each run spends extra stages near its own end). The values
at k = 37 and 39 are prefixes of the runs at 38 and 40 only, so they carry the end effect described below.

**Fits** (`diag2.py` for the ranges ending at 40; the same fit restricted to k <= 36 for the last two rows): N =
a k^(3/2) + b k + c, least squares [N].

| k range | a for N_best | a for N_dir | a for N_pipe on the same k |
|---|---|---|---|
| [10, 40] | 1.20 | 1.13 | 0.96 |
| [14, 40] | 1.25 | 1.14 | 0.96 |
| [18, 40] | 1.42 | 1.23 | 0.97 |
| [22, 40] | 1.70 | 1.45 | 0.93 (0.94 for the k of N_dir) |
| [10, 36] | 1.06 | 1.02 | 0.96 |
| [22, 36] | 1.18 | 0.93 | 0.91 |

Corrections (B-1, B-5): the N_dir values on [10, 36] and [22, 36] were given as 1.00 and 0.83, which are not reproduced
from the stored runs (check B gets 1.02 and 0.93 with N_dir(26) = 128; recomputed on 2026-12-12 from the runs that
`diag2.py` reads: 1.021 and 0.927); the old values probably came from an earlier set of runs. The [22, 36] value moves
between 0.75 and 1.61 if N_dir(26) = 129 is used or one of the runs at k = 33, 34, 36 is left out (check B), which only
confirms that these fits are not evidence. The duplicated separator row of this table was removed.

The three-parameter fits do not resolve the constant on k <= 40: the pipeline's own values give a between 0.86 and
0.98 depending on the range (asymptotically 0.943), and a for the beam moves between 0.93 and 1.70; it is above the
pipeline's on every range that includes k = 38-40, because the beam loses ground there (next paragraph). These fits are not
evidence either way.

**Per-order counts** (`moves.py`). c_j = d_(j+1) - d_j = number of stages of order exactly j. Least squares
c_j = al sqrt(j) + be over the middle of each run (j from about k/2 to k - 3, away from the opening and the end):

| run | al (middle range) | be | pipeline r_j on the same j |
|---|---|---|---|
| k = 31 | 1.40 (j = 15..28) | -0.53 | 1.26 sqrt(j) + 0.60 |
| k = 36 | 1.33-1.42 (j = 16..33, 18..33) | -0.14 to -0.61 | 1.38-1.52 sqrt(j) |
| k = 38 | 1.41 (j = 16..35, 19..35) | -0.43 | 1.31-1.42 sqrt(j) |
| k = 40 | 1.64-1.73 (j = 16..37, 20..37) | -1.5 to -2.0 | 1.34-1.43 sqrt(j) |

sqrt 2 = 1.414 is the pipeline's asymptotic slope (r_j = about sqrt(2j)). Up to k = 38 the beam's slope is the same
within the resolution of these fits (+-0.1), with an offset about 0.5 below the pipeline's (it saves about half a stage
per order in the middle range and loses part of it at the end of the run: 9-10 stages for the last orders at k = 38
against 8-9). In the k = 40 run the slope is larger (1.64-1.73): there the beam saves at small j (4-6 stages per order
at j = 11-25) and has the pipeline's counts or one more at j = 30-39 (8, 9, 9, 8, 9, 9 against 8, 8, 9, 9, 9, 9).

### 2.3 Reading of the data [H]

1. **Neither shown nor excluded: a smaller constant** (rewritten after A-7, A-8, A-11, A-12). If the beam's constant
   were a_b < 0.943, the difference N_pipe - N_best would grow by about 1.5 (0.943 - a_b) sqrt(k) per degree, i.e. by
   more than 0.6 per degree at k = 36 for a_b < 0.87. The observed difference rises by about 0.58 per degree from k = 8
   to k = 32 ((20 - 6)/24; earlier versions of this note said 0.3, A-7), and by 0.42 per degree from k = 20 to 32 (15 to
   20). By the criterion just stated, 0.58 per degree at k of about 20 corresponds to a_b of about 0.86, and 0.42 per
   degree to a_b of about 0.89 (A-7). The difference then stays at 20 for k = 32-36 and falls to 17, 16, 16 at k = 38,
   39, 40; only this plateau and decline point toward the pipeline's constant, and at k = 37-40 the runs are partly
   limited by the beam's myopia near its target. More precisely, the rise per degree is 1.5 (a_pipe - a_b) sqrt(k) +
   (b_pipe - b_b) + O(k^(-1/2)); with sqrt(k) between 4.5 and 6 on k = 20..36, a change of 0.1 in the constant is
   equivalent to a change of about 0.7-0.9 in the linear coefficient, so the per-degree data cannot separate the two
   (A-8). Two biases (A-12): N_best mixes search efforts (B = 120, 60 or 20, Section 2.1), and with fixed B and growing k
   the beam's effort relative to the size of the search space falls, which by itself would make its advantage stop
   growing. **[H] On k <= 40 these data neither show nor exclude a constant below 0.943** (A-8). The counts are modulo P
   and the beam is heuristic. At k = 36-40 the beam is losing ground to the pipeline, which may be an end effect of the
   search rather than a property of the systems.
2. **Sensitivity.** B = 60 at k = 26: 128 (B = 20: 129; prefix of other runs: 127). Layers up to length 8 (instead of 6):
   130 at k = 26 (worse) and 162 at k = 30 (same). So neither a wider beam nor longer layers changes the picture at
   these k [M].
3. **Structure of the best systems** (k = 31, 33, 36, 38; `moves.py`). After the opening, about 55% of the stages come
   in "layer" macro moves (distinct fresh nodes, consecutive orders; lengths 3-6, mostly 5-6 at k = 38), about 20-25%
   are single stages at special nodes (roots of a rank-drop polynomial; about one per order), and the rest are fresh or
   repeated single nodes (11-28 repeated-node stages). The per-order counts form the pipeline's staircase (plateaus of
   length about c at height c), shifted down by about one in the plateau value, with a one-stage spike where the
   plateau rises (e.g. k = 36: 4,4,4,4,6,5,5,5,5,5,7,6,6,6,6,6,8,7,7,8,7,7,7,7,8,8 for j = 10..35). This is the pipeline
   (layers of increasing length) plus one special-node stage per order; the special stage appears to replace one stage
   of the layer at that order. The saving of the opening (6-8 stages at k = 8-10) grows to 15-20 by k = 32 (the other
   8-12 stages accrued between k = 10 and 32, A-11) and then stays there over the five values k = 32-36 before
   declining. One possibility is that the pattern does not compound and that a construction built from it would change
   the linear term, not the constant [H]; this rests on that plateau of five values and is not a consequence of the data
   (A-11). To lower the constant one would need moves whose usefulness per stage grows faster than in layers (a layer of
   length m costs m stages for T(m) useful pairs); none of the moves found by the beam does that.

### 2.4 Files (Diagnostic 2)

- `game/` (code copies, `launch.sh`); `res2/wm*.json`, `res2/wv*.json` (systems modulo P: A, eta, nodes, functionals,
  move log, d-sequence; `wv26_B60`, `wv26_M8`, `wv30_M8` are the sensitivity runs) and their logs.
- `diag2.py ../game_search2/res res2` (table and fits), `moves.py res2/wm40.json` (structure, per-order fits),
  `pipe_counts.py`, `pipe_counts.json`.
- The systems are one-end systems for linear problems modulo P, not RK methods; nothing was lifted to characteristic 0,
  so no method files are stored.

## 3. What is open

- Diagnostic 1: done since 2026-12-12: the extended-table bounds for orders 101..5000 have been checked twice (Section 1.3,
  file `lower_bounds_thm11_101_5000.txt`), and check A's explicit family turned the sketch of 1.4 into a proof. Open:
  entering the thm11 values into FINDINGS and `figures/lower_bounds.txt` (supervisor's decision). In this framework
  the constant can only move through statements that cut the quadratic part 2g^2 + 2gh of N(g,h) [P, 1.4 (iv)]: a block
  bound better than L1, or a bound on the number of blocks at high kappa. Whether either is true is untested.
- Diagnostic 2: k >= 41 not run (k^6 time); a search that plans more than one move ahead near the target (the beam
  loses ground at k = 37-40), or the policy search of `../strategy_review/NEW_APPROACHES.md` idea 2, would be needed
  to say more about the upper constant.

## 4. Reproduction (workstation directory `~/rk_constants_diag`, a copy of the needed `realization/` files)

    realization/constants_diag:  g++ -O2 -std=c++17 -o count_big count_big.cpp -lpthread
                                 ./run_scen.sh CORE 80 2500 SCEN...      (about 50 s, 2.2 GB per scenario)
    gs:                          ./launch.sh CORE K...                   (warm-started beam, B = 20, macro 2-6)
                                 ./launch_var.sh CORE K B MACRO TAG      (sensitivity runs)
