# Check B of `realization/parallel/extrap_picard/NOTES.md` (extrapolation and Picard constructions for parallel methods)

Date: 2026-12-11. Independent checker B, for the realization supervisor. Another checker (A) works independently; I
did not coordinate with A. Nothing in `realization/parallel/extrap_picard/` was edited, and none of its code was
imported or run; all code here is my own.

**Labels.** [P] proved (argument checked here); [X] exact computation over Q; [M] exact modulo a prime; [N]
numerical (floating point); [Q] quoted, with location; [H] heuristic or judgment.

**Notation** (as in FINDINGS 169, 179, 201 and the note). An explicit RK method (A, b), s stages, stage 1 = y0.
*Level* of a stage = length of the longest dependency chain ending at it (stage 1 has level 0); *depth* = 1 + the
largest level. A *schedule in D steps* puts stage 1 at step 0 and every other stage at a step in 1..D-1 strictly after
all stages it depends on; it uses max (stages per step) processors. P(p) = least number of processors for classical
order p in p steps; S_dep(p) = least number of stages for order p at depth p. *Odd-step GBS*: explicit midpoint chains
(Euler start y_1 = y0 + H f(y0), then y_(k+1) = y_(k-1) + 2H f(y_k), no smoothing) with n = 1, 3, ..., p steps of size
H = 1/n, output = sum_n w_n y_n with the h^2-extrapolation weights (sum w_n = 1, sum w_n n^(-2j) = 0, j = 1..r-1,
p = 2r-1). GBS(2, ..., p): the same with even n. HLF = highest-level-first list scheduling.

## Verdict: **holds with corrections**

The main result (claim 1) holds in full: I rebuilt every stored tableau from the description with my own code, they
agree entry by entry, every tree condition through order p holds exactly, every condition of order p+1 fails, and my
own schedules on ceil(p/4) processors are valid. The negative results (claim 2) reproduce exactly (over Q, which
upgrades the [M] statements I reran to [X]), and the Picard bound is correct. The corrections concern labels, two
statements that say more than was tested, the Skeel-Tam page range, and a novelty remark that misses a passage of
Hairer-Norsett-Wanner (HNW) that states the key order property of odd-index extrapolation.

## Corrections

1. **Novelty (Section 2, "Novelty [H]").** HNW I (2nd ed.), Section II.9, "Dense Output for the GBS Method",
   pp. 237-238 [Q]: for step-number sequences with n_(j+1) - n_j = 0 mod 4 (e.g. 2, 6, 10, 14, ...) the midpoint values
   y_(n_j/2) all have odd index and "can therefore also be extrapolated" to give an approximation of y(x0 + H/2) "of
   order 2k - 1" (p. 238, with the remark that b_2j(x0) != 0 in Theorem 9.3). With H/2 as the step, this is exactly the
   odd-step GBS method (odd step numbers 1, 3, 5, ...) as an explicit RK method of order 2k - 1. HNW attribute the
   dense-output approach to Hairer and Ostermann (1990) "(see also Simonsen 1990)". So the *order* of odd-step
   extrapolation is in the literature (used for dense output); what the note adds is its use as a parallel method and
   the processor count ceil(p/4) [H, novelty of that part not settled]. The note should cite HNW pp. 237-238 and
   Hairer-Ostermann 1990, and it should not describe HNW's view of the odd-index expansion only by the p. 231 phrase
   "of no practical importance". Paper that would settle more: E. Hairer, A. Ostermann, *Dense output for extrapolation
   methods*, Numer. Math. 58 (1990) 419-439, doi:10.1007/BF01385634 (not in `literature/`).
2. **Skeel-Tam page range (Section 6, item (a)/(b) of the [H] paragraph; claim 3).** The printed header of the first
   page says 337-350, but the PDF has 13 pages, the text and references end on p. 349, and Crossref (publisher
   metadata for doi:10.1007/BF02139473) gives 337-349. So `../LITERATURE.md`'s 337-349 is right; "corrected page range"
   is not a correction. Suggest: "337-349 (the printed header says 337-350)".
3. **Picard label (Section 4, and Summary item 3).** "[X, mod-prime rank tests]" mixes labels: the tests in
   `picard.py` are modulo a prime, so [M]. My own exact rerun over Q (below) gives the same orders, so the statement
   may now be labeled [X] with a pointer to this check.
4. **Scope of the chain-skeleton negative results (Summary item 2).** (a) The heading "Even p = 0 mod 4: no improvement
   from chain skeletons" generalizes from p = 8 only; p = 12, 16 were not searched. It should say "p = 8" (the general
   statement is [H], as Section 3 already says). (b) "Exhaustive search over all skeletons of midpoint and Euler chains"
   omits a stated library restriction: a midpoint and an Euler chain with the same H are never used together (they
   share their first stage); this is mentioned only in the "Not tried" list of Section 3 and in the docstring of
   `exhaust.py`. My searches include those branched skeletons (results below: nothing new at p = 5, 6, 7, and none
   feasible at p = 8 with n <= 9, over Q).
5. **Free final layer (Summary item 2, "[N]").** "does not reach order 8" rests on 6 starts (K = 2) and 2 starts (K = 4).
   That is a weak negative; my rerun (20 and 8 more starts, below) agrees, but the wording should be "was not reached
   in N starts of a local least-squares search" rather than "never reaches".

Minor: in Section 1, Table 2, the "now" entries for p = 10, 12, 14, 16 have no labels; GBS(2, ..., p) with its HLF
schedule is [X] for all of them by `table_check.py` below (the "before" row gives [P] for 12, 14, 16 and [X] for 10).

## 1. Claim 1: odd-step GBS, order p at depth p on ceil(p/4) processors

**Construction (own code, `build_check.py`).** For each odd n the chain is simulated symbolically: each value y_k is a
vector of coefficients of the f-values of earlier stages; y_k (k = 1..n-1) becomes a stage whose A-row is that vector,
and y_n is the output of the chain. The weights w_n are obtained by solving the Vandermonde system exactly (Fraction
Gauss-Jordan), not from the closed form. Stage order: stage 1, then the chains n = 3, 5, ..., p.

**Results [X]** (`logs/build_p3_9.log`, `build_p11.log`, `build_p13.log`, `build_p15.log`):

| p | stages (= (p^2+3)/4) | stored file | trees of order <= p | fail | trees of order p+1 | fail | depth | processors (own schedule) |
|---|---|---|---|---|---|---|---|---|
| 3 | 3 | identical (6 entries) | 4 | 0 | 4 | 4 | 3 | 1 |
| 5 | 7 | identical (28) | 17 | 0 | 20 | 20 | 5 | 2 |
| 7 | 13 | identical (91) | 85 | 0 | 115 | 115 | 7 | 2 |
| 9 | 21 | identical (231) | 486 | 0 | 719 | 719 | 9 | 3 |
| 11 | 31 | identical (496) | 3047 | 0 | 4766 | 4766 | 11 | 3 |
| 13 | 43 | identical (946) | 20299 | 0 | 32973 | 32973 | 13 | 4 |
| 15 | 57 | identical (1653) | 141083 | 0 | 235381 | 235381 | 15 | 4 |

"Identical" = every entry of the strict lower triangle of A and every b_i agrees exactly with the author's file in
`realization/parallel/extrap_picard/methods/` (same stage order). All trees were checked, for p = 15 too (4.6 s,
0.38 GB), including all trees of order p+1, so the order is exactly p; b A^p 1 = 0 as well. The level sizes agree
with the file headers.

**Order checker.** Trees are generated as multisets of earlier trees (counts 1, 1, 2, 4, 9, 20, 48, ..., 87811,
235381 agree with the known sequence); Phi(t) is computed in integers with A scaled by L = lcm of its denominators,
and gamma(t) b.Phi(t) = 1 is tested exactly. Controls (`controls.py`, `logs/controls.log`): RK4 passes order 4 and
fails all 9 conditions of order 5; GBS(2, 4, 6) (10 stages) passes order 6 and fails all 48 of order 7; perturbing
one b entry or one A entry of the p = 9 method by 1e-12 makes conditions of every order 2..10 fail.

**Schedules [X].** (i) Pairing schedule (`build_check.py`): the longest chain (p-1 stages) alone on one processor, and
the chains of 2k and p-1-2k stages one after the other on one processor; ceil(r/2) processors with r = (p+1)/2, i.e.
ceil(p/4) for odd p. Unlike McNaughton's rule it never splits a chain. (ii) HLF list scheduling (`table_check.py`).
Both were checked by an independent verifier (stage 1 alone at step 0, every other stage at a step in 1..p-1 strictly
after each stage it depends on, at most P stages per step). Widths (pairing): p = 11: 1, 3 x 10; p = 15: 1, 4 x 14.
The schedules written in the headers of the author's files also pass my verifier (`check_stored_schedules.py`,
`logs/stored_schedules.log`). For every p checked, ceil(p/4) equals the counting bound ceil((s-1)/(p-1)) for these
tableaux, so no schedule of these tableaux does better.

**Proof [P].** I checked the argument of Section 2 against HNW I, Section II.9: Theorem 9.3 (Gragg 1964) is on p. 231
[Q]: for x = x0 + (2k+1)h, y(x) - y_h(x) = sum_(j=1..l) b_2j(x) h^(2j) + h^(2l+2) B(x, h), with b_2j(x0) != 0 in general.
Applying it with x = x0 + H, h = H/n for odd n and l = r-1, the extrapolation weights cancel the terms j = 1..r-1 for
any values of b_2j(x0 + H), leaving O(H^(2r)): local error O(H^(p+1)), order >= p. Order <= depth because A^p = 0 for a
method of depth p, so the tall tree of order p+1 (b A^p 1 = 1/(p+1)!) fails. Stage count 1 + sum_(k=0..r-1) 2k =
1 + r(r-1) = (p^2+3)/4. Processor count: as above. The argument is correct. (The exact computations above make the
proof unnecessary for p <= 15.)

**Consequences.** P(11) <= 3, P(15) <= 4 [X]; P(7) = 2 [X + P], the lower bound P(p) >= 2 for p >= 5 being the counting
bound P(p) >= (S(p)-1)/(p-1) with S(p) > p for p >= 5 (FINDINGS 168); S_dep(9) <= 21, S_dep(11) <= 31, S_dep(13) <= 43,
S_dep(15) <= 57 [X]. All confirmed. The previous best values (S_dep(9) between 13 and 24, `../../parallel/NOTES2.md`
Section 6; truncated GBS 36, 49, 64 stages at p = 11, 13, 15, FINDINGS 201) are larger, so these are improvements.
My own tableaux are in `methods/` (identical to the author's).

## 2. Claim 2: negative results

### 2a. Least-stage chain skeletons, own exhaustive search (`skel_search_b.py`)

Library: chain types (kind, H), kind in {mid, eul}, H = 1/n; a skeleton picks a prefix length m <= p-1 for each type;
b is free on all stages; feasible = the order-p conditions (linear in b) are consistent. Only skeletons with exactly
BUDGET non-root stages and a chain of length p-1 are tested (order p needs depth p; adding stages never hurts, and a
smaller feasible skeleton can always be padded with a stage of an unused type). Two modes: *author* (mid and eul with
the same H not both used, as in `exhaust.py`) and *branch* (also allowed, the shared first stage counted once).
Feasibility is tested **exactly over Q**: the tree rows are reduced exactly to a basis of the row space of
[Phi_library | g] (this keeps every column relation), each column is scaled to integers, and ranks are computed by
fraction-free (Bareiss) elimination. At p = 5, 6 the reduced test was compared with a plain Fraction rank on all tree
rows: same counts and same feasible sets.

| p | n | budget | mode | skeletons | feasible over Q [X] | author's count, result [M] |
|---|---|---|---|---|---|---|
| 5 | 1..8 | 5 | author / branch | 112 / 128 | 0 / 0 | 112, 0 |
| 5 | 1..8 | 6 | author / branch | 560 / 688 | 1 / 1: mid 1/3 (2 stages) + mid 1/5 (4) = odd-step {3, 5} | 560, same |
| 6 | 1..8 | 8 | author / branch | 2128 / 2928 | 0 / 0 | 2128, 0 |
| 6 | 1..8 | 9 | author / branch | 6832 / 10648 | 1 / 1: H = 1/2, 1/4, 1/6 with 1, 3, 5 stages = GBS(2, 4, 6) | 6832, same |
| 7 | 1..8 | 11 | author / branch | 19152 / 34504 | 0 / 0 | 19152, 0 |
| 7 | 1..8 | 12 | author / branch | 48160 / 101752 | 1 / 1: odd-step {3, 5, 7} | 48160, same |
| 8 | 2, 4, 6, 8 | 16 | branch | 15680 | 1: GBS(2, 4, 6, 8) (positive control) | - |
| 8 | 1..9 | 14 | author | 244224 | 0 | 244224, 0 |
| 8 | 1..9 | 14 | branch | 560124 | 0 | - |

(p = 5, 6 on the laptop, `logs/skel_p5.log`, `logs/skel_p6.log`; p = 7, 8 on the workstation, `logs/ws_run_A.log`,
`logs/ws_run_B.log`; p = 8 in two shards each.) So the least-stage statements at p = 5, 6, 7 and the p = 8, n <= 9
statement of the note hold over Q for the author's library, and also when branched mid/Euler pairs are allowed. The
skeleton counts agree with the author's logs exactly, which is evidence that the two enumerations define the same
search space. I did not rerun the wider p = 8 libraries (n <= 12; H = k/n), which remain [M].

**Are the library restrictions stated clearly enough? [H]** Mostly yes: Section 3 gives the kinds, the step sizes,
the prefix structure, free b, and the stage budget, and labels the generalization to p = 0 mod 4 as [H]. Two gaps
(Correction 4): the mid/Euler exclusion is not stated where the results are stated, and the Summary heading speaks of
p = 0 mod 4 instead of p = 8. A reader should also be told that all chains start at y0 with no coupling between chains
(implicit in the definition of a skeleton), so the search says nothing about general A with a few extra couplings.

### 2b. Free final layer [N] (`lastlayer_b.py`)

Own code: base = the odd-step order-7 tableau (depth 7); K new stages with rows free over all 13 base stages (so they
can share step 7), b free; minimize max |gamma(t) b.Phi(t) - 1| over the 200 trees of order <= 8 (variable projection,
scipy LM with finite differences). Positive control: truncated GBS(2, 4, 6, 8) (16 stages, depth 7) plus K = 1;
the exact row of the deleted stage gives residual 3e-15. Workstation, MAXNFEV = 3000 (`logs/ws_run_C.log`,
`logs/ws_run_D.log`):

| base, order, K | starts | best max residual | all starts |
|---|---|---|---|
| truncated GBS(2,4,6,8), 8, K = 1 (control) | 6 | 1.1e-3 | 1.1e-3 to 7.4e-3, still decreasing at the evaluation limit |
| odd-step order 7, 8, K = 2 | 20 | 0.0890 | all 0.0890-0.0891 |
| odd-step order 7, 8, K = 4 | 8 | 0.0890 | all 0.0890-0.0893 |
| odd-step order 5, 6, K = 1 | 10 | 0.0947 | 0.0947-0.0955 |

[N] Every start on the odd-step base stops at the same value as the author's (0.089 at p = 8, about 0.095 at p = 6),
while the control goes about two orders of magnitude lower. My control did not converge to 0 (the author's did, to
5e-15): with a finite-difference Jacobian, LM approaches that zero slowly. The control therefore shows only that the
search can go well below the 0.089 plateau when a solution exists, not that it would find one. My judgment [H]: the
identical plateau over 28 starts and K = 2, 4 points to a real obstruction, but this stays numerical evidence, and
labeled [N] as the note does.

### 2c. Picard lower bound [P] and the equispaced data

The argument of Section 4 is correct. In the family (level 1: Y_i = y0 + c_i h f(y0); level k: interpolatory
quadrature on {0, c_1, ..., c_m} applied to the previous level), every stage has abscissa in {0, c_1, ..., c_m}
(the quadrature integrates 1 exactly; my code asserts it). With b free, the bushy-tree conditions sum b_i c_i^k =
1/(k+1), k = 0..p-1, give a quadrature rule on at most m+1 distinct points (weights = sums of b over stages with the
same abscissa) that is exact for degree p-1. An N-point rule is not exact for the degree-2N polynomial prod (t - x_i)^2,
so p-1 <= 2(m+1) - 1, i.e. m >= p/2 - 1. The bound holds at every depth; it applies only to this family (fixed node
set, as stated).

Own exact rerun (`picard_b.py`, `logs/picard_b.log`, over Q, depths 2..9): nodes {1}, {1/2, 1}, {1/3, 2/3, 1},
{1/4, 1/2, 3/4, 1} reach orders 2, 4, 4, 6 at every depth >= 2, 4, 4, 6 respectively, with free b [X] -- the same as
`logs/picard_small.log`. (I did not recompute the "plain Picard output" column.)

**KbW's DC-Euler [Q].** Ketcheson-bin Waheed 2014, Table 1 (p. 185): DC-Euler with theta = 0 has s = (p-1)^2 + 1,
s_seq = 2(p-1), P = p-1; Fig. 4 (p. 184): s_seq = 6 for p = 4; Algorithm 3 (p. 181) starts with p-1 sequential Euler
predictor steps. So the depth is 2(p-1), as the note says.

## 3. Claim 3: Skeel and Tam (1992)

I read `literature/bf02139473.pdf` in full (13 pages). The note's summary is accurate [Q]:
- framework: explicit general linear methods with k saved values and m stages of up to q concurrent evaluations
  (p. 340-341);
- Theorem 1 (p. 342) and Corollary 1 (p. 343): for y' = lambda y a q-processor m-stage method with rank B = r < q is
  equivalent to an r-processor one; for one-step and straight multistep methods (rank B = 1) more than one processor
  offers no advantage on y' = lambda y;
- Theorem 2, Corollary 2 (pp. 343-344): more processors than saved values never help on y' = lambda y;
- Lemma 1 (p. 344): deg alpha_j <= min(jm, qm);
- p. 340: the heuristic remarks (m parallel stages can remove the elementary differentials of trees with at most m
  levels; "exactly p" stages for a parallel order-p RK method, stated without proof; about p^2/4 sequential via GBS
  with steps h/(2k); speedup about p/4).
There is no result in it on the number of processors needed at depth p for classical order or for non-autonomous
linear problems, so nothing in it changes a bound on P(p). Claim 3 holds, except the page range (Correction 2).
I did not check the statement about Kiehl 1995 (not in `literature/`).

## 4. Table of best upper bounds on P(p), p = 7..16

Checked against FINDINGS 169, 179, 201, `../../parallel/NOTES2.md` Section 6, `../../parallel/truncgbs_check/`, and
my own exact run of both families (`table_check.py`, `logs/table_check.log`: all trees of order <= p exact, tall tree
of order p+1 fails, HLF schedule verified, processors = counting bound for the tableau):

| p | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|
| note, before | 2 [N] (3 [X]) | 2 [N] (3 [X]) | 3 [X] | 3 [X] | 4 [X] | 4 [P] | 4 [X] | 4 [P] | 5 [X] | 5 [P] |
| note, now | 2 [X] | 2 [N] | 3 [X] | 3 | 3 [X] | 4 | 4 [X] | 4 | 4 [X] | 5 |
| source of "before" | F169; trunc. GBS r = 4 | F169, F179; GBS | F201 | GBS | F201 | GBS | truncgbs_check r = 7 | GBS | truncgbs_check r = 8 | GBS |
| my exact family bound | 2 (odd) | 3 (GBS) | 3 (odd) | 3 (GBS) | 3 (odd) | 4 (GBS) | 4 (odd) | 4 (GBS) | 4 (odd) | 5 (GBS) |

Every entry agrees with the repository and with my computation. The conjecture row ceil(p/4) = 2, 2, 3, 3, 3, 3, 4,
4, 4, 4 is right, and the upper bounds now meet it at every p in 7..16 except 12 and 16 (p = 0 mod 4; P(8) = 2 is
known numerically). Lower bounds are unchanged (P(p) >= 2 for p >= 5 [P]).

## 5. Files and reproduction

All in `realization/checks/extrap_picard_b/`:
- `build_check.py p [stored_file] [--tall-only]`: construction, comparison, exact order check, depth, schedules.
- `controls.py`: checker controls. `write_methods.py`: writes `methods/` (7 tableaux, p = 3..15).
- `check_stored_schedules.py DIR`: verifies the schedules in the author's file headers.
- `table_check.py PMIN PMAX`: both families, p = 7..16 (about 8 s, 0.39 GB).
- `skel_search_b.py p BUDGET NLIST {author|branch} [plain|reduced] [shard nshards]`: exact skeleton search.
- `picard_b.py DMAX NODES...`: exact Picard family check.
- `lastlayer_b.py p K {odd|trunc} NSTARTS SEED`: numerical final-layer test (env MAXNFEV).
- `run_ws.sh`, `run_ws_ll.sh`: workstation launchers (cores 35, 36, MemoryMax 16G); `logs/`.

Laptop runs took under 35 s each and under 0.4 GB. Workstation (folder `rk_extrap_b`, cores 35 and 36, MemoryMax 16G,
single-threaded; PIDs in `logs/ws_pids.txt`): `run_ws.sh` A (p = 7 searches, p = 8 shard 0) and B (p = 8 shard 1),
about 5 min per author shard and 12.5 min per branch shard; `run_ws_ll.sh` C and D (final layer). The first launch of D
failed at once (it ran from the wrong directory) and was relaunched; nothing else failed. All jobs have finished;
cores 35 and 36 are free.
