# Exact blocks at high kappa: data, a node lemma, and the constant 1/3 for methods with distinct nodes

Checked twice (checks/block_count_a, checks/block_count_b); corrections applied 2026-12-12.
([A] = `../checks/block_count_a/CHECK.md`, [B] = `../checks/block_count_b/CHECK.md`, two independent AI checkers. Correction
n of check A is cited as A-n, correction n of check B as B-n; the list is in Section 7.)

Date: 2026-12-12. One AI agent; two independent AI checks. Not peer reviewed, not formalized. Task: attack the per-block
bound that controls the leading constant a of S(p) >= a p^(3/2) (now a = 1/(3 sqrt 2) = 0.2357,
`../constants_diag/NOTES.md`, Diagnostic 1).

Labels: [P] proved here by hand (checked by [A]; Lemma D also by [B]; as noted at each statement); [X] exact integer
computation; [M] exact computation modulo the prime P = 2147483579; [N] numerical (least-squares fits); [H] hypothesis or
reading of data; [Q] quoted (place given).
[S2] = `../superlinear/step_two/NOTES.md`; [SL] = `../superlinear/PROOF.md`; [G13] = `../growth13/NOTES.md`;
[CD] = `../constants_diag/NOTES.md`; [IP] = `../h1_lemmaIprime/NOTES.md`; [GM] = `../growth_measure/NOTES.md`;
[SP] = `writeup/proof/short_proofs.tex` (repository root).

**Notation** (as in [S2] Section 1 and [G13] Section 0). d_k = dim F_k (columns with polynomial 0 from words of length
<= k, at the start end), dh_k the same for rows (finish end); g_k = d_(k+1) - d_k. Fix a level k. U_j(s) = polynomials of
degree <= j (vanishing at 0) killed by the rows of order >= j on stages <= s; x = dim U_k, kappa = dim U_(k+1) - x - 1. A
stage of order h_s is an *alpha* at level k if h_s = k, a *beta* if h_s = k+1, a *rho* if h_s >= k+2; it is *new* if it
cuts U_k, *down* if it cuts U_(k+1) but not U_k. X != 0 from the first old alpha or down stage on. An *exact block* is a
maximal run of stages without alpha, beta or down stage; (a, b] = the block (a the stage before its first stage, b its
last new stage); q = its number of new stages; kappa is constant in it. S (from A) and tau (from D) act on
Q = Z_b/Z_a as in [S2] Section 1. L1 [Q, S2 Lemma 1]: q <= 2 kappa + e, where e = dim ker(S on W_b) <= 1 (equivalently
dim(W_b cap <e_1>): e = 1 exactly when every polynomial of U_(k+1)(b) has zero coefficient of t); e = 0 if X = 0 at the end
of the block, and the count uses only e <= [X(b) != 0] (B-2). g, h = numbers of alphas and betas at level k (g = g_k,
h = g_(k+1)); N(g,h) = largest number of new stages at level k allowed by the count of [G13] (`count13.py`). "Pairs" of a
block: sum over D-entries c of floor(m_c/2), m_c = number of new stages of the block with D-entry c (at the start end the
D-entries are the nodes; at the finish end they are 1 - node, with the same multiplicities; A-3). pi = sum over node values
c of floor(M_c/2), M_c = multiplicity of c among all stages of the method ("equal-node pairs" of the method).
S(p) = least number of stages of an explicit method of order p (general minimum, as in [CD]); S_dist(p) = the same over
explicit methods with pairwise distinct nodes; S_pi(p) = the same over explicit methods with at most pi equal-node pairs
(A-5).

## Summary

1. **Data [M]** (Section 1; reproduced by [A] and [B] with independent code, [M], and [X] for the nine plays over Q). In 62
   stored one-end systems (game plays of `../game_search/` and `../constants_diag/res2/`, K = 4..40), all 1,829 exact
   blocks have q <= kappa + 1; only one has q > kappa + e (wm38, level 35 = K - 3, kappa = 8, q = 9, X = 0), and it contains
   3 pairs. No block has q >= 2 kappa - 1 at kappa >= 2. The near-maximal blocks of the count (about 2 kappa, repeated after
   every beta) never occur. The typical pattern at level k is alphas, each followed by a short block (q of about kappa - 2),
   the betas with blocks of 1-5, and a descent of downs with **empty** blocks (`rd x kappa`), where the count puts blocks of
   2 kappa + 1. In all 19 blocks with an equal-node pair, rank S equals the number of pairs (sum 30) [M, X; A Section 6,
   B Section 1.2].
2. **Lemma D [P, checked twice: A Section 1, B Section 2]** (Section 2). *In an exact block, q <= kappa + e + (pairs of
   the block).* So an exact block whose new stages have pairwise distinct nodes has at most kappa + e new stages: this is
   exactly the unproved rule "blkhalf" of [CD]. Long blocks need equal nodes inside the block. The one known long block of
   a kill (`../h1_t1/` item 1: 4 = 2 kappa new stages at nodes 0, 1, 1, 3) has one pair and attains the bound (recomputed
   over Q by [B], [X]); the excess block of the data has three pairs. Lemma D held in all 1,829 blocks (`lemD_test.py`),
   and every step of its proof was verified on every block by [A] and [B] [M/X].
3. **Methods with pairwise distinct nodes: S_dist(p) >= p^(3/2)/3 - 1.12 p - O(p^(1/2)) [P, checked twice; Section 3.2]**,
   against p^(3/2)/(3 sqrt 2) in general. The bound holds for the least number of stages over generalized tableaux of order
   p with pairwise distinct nodes; the reduction of `lem:min` of [SP] never increases node multiplicities, so it stays in
   this class, and the argument uses minimality only through the spanning properties that the reduction provides (A-5).
   With pi equal-node pairs: S_pi(p) >= p^(3/2)/3 - O(p + pi p^(1/2)), so the constant is 1/3 when pi = o(p) (A-7).
   The count with Lemma D (scenario bud0, identical to blkhalf of [CD] at all 4,981 orders 20-5000) gives 388 at order 100
   (general count 351), 1052 at 200, 11125 at 1000 [X, reproduced by [B]; conditional as in [CD] and, for the class of
   distinct-node methods, on every rule of the full count holding for the class-minimal tableau, which is not checked
   (A-6)]. It is at least the general count at every order 20-5000, and larger at every order >= 38 except 47-49, where it
   equals it (133, 136, 140) [X, B-1]. With pi equal-node pairs, the table is N(g,h) = min(N_general, N_distinct + pi)
   [X, g + h <= 40 for pi = 1, 2, 3, 5, 10, 20, and g + h <= 80 for pi = 1, 3, 10; B Section 3.3], and the bounds for
   pi = 1, 2, 3, 5, 10 are in Section 3.1.
4. **The record explicit methods are confluent, so this result does not bound them.** The record explicit methods have
   pi = 3-5 equal-node pairs at orders 12-19 and pi = 10-15 at orders 33-38, each node value occurring at most twice
   [Q, counted by the supervisor 2026-12-12; not recounted here]. So the distinct-node bound does not apply to them. The
   pi-pair bounds apply in principle but give nothing beyond the general count at these orders: the 3.1 rows equal the
   general count at orders 20-43 for pi = 3, 20-59 for pi = 5 and 20-83 for pi = 10 [X, B], and larger pi can only lower
   the bound (N_R increases with R), so for pi = 10-15 nothing is gained at orders 33-38; orders 12-19 are below the range
   of the 3.1 computation (20-5000), and the asymptotic form S_pi(p) >= p^(3/2)/3 - O(p + pi p^(1/2)) says nothing there. What would matter for them is a bound on the number of levels at which one
   equal-node pair can produce excess (q > kappa + e) [H] (Section 4).
5. **The general case is not settled** (Section 4). A chain pair (two stages at one node with functionals psi o J and
   psi) gives rank 1 to S at every level at which both stages are new and in one exact block [P]. Reading [H] (A-8):
   counting pairs alone then does not bound the excess summed over all levels. What would be needed is a bound on the
   number of levels at which one pair produces *excess* (q > kappa + e, which also needs ker S saturated). Lemma D gives a
   per-level budget pi, but no per-pair bound on the number of levels with excess [P, A Section 6]. The data are
   consistent with such a bound (one excess block in 1,829, at a run's end), but the adversarial search in plays is weak
   (Section 1.3), so this is [H].
6. Exit criterion of the task: the data show **no** recurrence of near-maximal blocks, so the lever is not refuted; it is
   now proved for methods with distinct nodes and reduced, in general, to equal-node pairs.

## 1. Data

### 1.1 Programs [M]

- `fromsys.py`: from (A, C, eta) alone (mod P), the pairs (w eta, w(J,t)1), |w| <= j, in echelon form; U_j(s) =
  polynomials of the elements of E_j that vanish at stages 0..s (valid under admissibility, [GM] Section 1 with the
  correction of check A); stage orders h_s = largest j with s not a pivot of F_j. Checks admissibility at every level.
- `blocks.py`: events, kappa, X, exact blocks at every level k <= K-2. Fail-fast checks at every level: recomputed
  orders = stored orders; the cut levels from (A, C, eta) = those from the stored functionals NU (for the files that
  have NU); U_k killed; exactly k new stages; no action before the first alpha ([S2] 3(a)); kappa >= 0 while
  U_k != 0; L1; Lemma 2 of [S2] (kappa = 0: q <= 1). None failed. Stage 0 (node 0, functional ev_0) is the stage "o"
  of [S2] and is not counted.
- `summ_blocks.py`, `lemD_test.py`: summaries and the test of Lemma D. Logs `logs/summ_all.log`, `logs/lemD_all.log`,
  `logs/blocks_wm40.log` (event strings of the K = 40 play). Number-field files (qnf7, qnf8) and qr10, qr11 (integers
  too long for the default conversion) were skipped here; [B] analyzed qr10, qr11 modulo P (6 and 9 blocks, all q = 1,
  no excess, all proof steps hold) [M].

### 1.2 Results [M] (reproduced by [A], [M], and [B], [M] and [X])

Files: `../game_search/res/` q4-q6, qr4-qr9 (exact over Q, reduced mod P), r4-r12, s4-s29, mac12-mac29, w11-w14,
seed12, seed20; `../constants_diag/res2/` wm22-wm40, wv26, wv30. 1,829 exact blocks.

| kappa | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| largest q seen | 1 | 2 | 2 | 3 | 4 | 6 | 7 | 9 | 7 | 2 | 3 |
| L1 bound 2 kappa (+1) | 2-3 | 4-5 | 6-7 | 8-9 | 10-11 | 12-13 | 14-15 | 16-17 | 18-19 | 20-21 | 22-23 |

Mean q by phase: ascent (before the last alpha) 1.81 at mean kappa 4.0; beta phase 2.17 at mean kappa 5.1; descent
1.75 at mean kappa 3.9. Example, level 30 of wm40 (kappa up to 8):
`A+x2 B+ A+ B+ r+ A+ B+ r+x2 A+ B+ r+x3 A+ B+ r+x3 A+ r+ A+ B+ r+x5 B+ rdx6 Bd rdx2`.
Positive control: the extraction does report excess when it occurs (wm38, level 35, q = 9 > kappa = 8, with three
equal-node pairs (node multiplicities 2, 2, 2, 1, 1, 1), rank S = 3, dim ker S = 6, at the end of the run where orders
are capped at K). [H] The near-optimal plays are produced by heuristic beams, so these data describe good constructions,
not all admissible sequences.

Additions from the checks [M/X]: 19 blocks contain an equal-node pair, and in all of them rank S = number of pairs (sum 30);
rank S = 0 on every block with distinct nodes ([A] Sections 6-7, [B] Section 1.2). On the exact e (B-2): e = 1 in 19 of the
113 blocks with X(b) != 0, and e = 0 in every block with X(b) = 0; so Lemma D with the exact e is sharper than with
e <= [X(b) != 0] ([B] Section 1.2). The nine plays over Q give the same blocks over Q and modulo P [X].

### 1.3 Adversarial search in plays [M, heuristic]

`adv2.py` replays a stored play up to an alpha at level k and then adds only stages that are new at level k inside an
exact block (chain moves of `env.py` with one or two stages at fresh, special or earlier nodes, order >= k+2), plus
up to two "preparation" stages that do nothing at level k, and one new beta between blocks. Runs on wm40 and wm30
(levels 12-28, kappa 3-6, starting after the last alpha or mid-ascent, seeds 1-3; `logs/adv*`): the longest block
found had q = 5 at kappa = 6, every block had distinct nodes, and chain pairs were never accepted as block moves.
Often no slack is left at level k+2 for generic nodes, and no new beta is found. In all 65 blocks of these runs
(`logs/ws/adv2_c*.log`, `logs/ws/r1/`): largest q = 3, 3, 5 at kappa = 4, 5, 6, and no block contains an equal-node pair.
**Positive control** (`logs/ws/ctrl_c42.log`): started just before the excess block of wm38 (level 35 = K - 3, x = 10,
kappa = 8, X = 0), the same search finds q = 10 with 3 equal-node pairs in all three seeds (chain pairs and repeated
earlier nodes, orders 37-38), one more than the play itself (9), within Lemma D's bound 8 + 0 + 3 = 11. So the search
can find excess blocks, but only found them next to the top level K, where the orders K-1, K still have slack.
[H] Reading: excess needs both equal nodes and slack at the levels just above k; in the interior of the plays the
slack at level k+2 is exhausted, so even kappa + e is not reached. This is weak evidence for the general lever: the
search uses generic functionals. Nothing in this section contradicts Lemma D or L1. (Neither check reran the adversary.)

## 2. Lemma D

**Lemma D [P, checked twice: A Section 1, B Section 2].** *Let (a, b] be an exact block at level k with kappa,
Q = Z_b/Z_a (dim Q = q), and m_c the number of new stages of the block with D-entry c (A-3). Then
q <= kappa + e + sum_c floor(m_c/2), with e = dim ker(S on W_b) <= 1 as in L1 (e = 0 if X(b) = 0; B-2). In particular,
if the new stages of the block have pairwise distinct nodes, q <= kappa + e.*

*Proof.* Notation of [S2] Section 1. On Q act S (from A) and tau = T o iota^(-1) (from D), iota: W_b/W_a -> Z_b/Z_a.
(i) tau is triangular with the D-entries of the new stages on the diagonal. The spaces Q_s = Z_s/Z_a (a <= s <= b) form a
flag; it grows by one exactly at the new stages, and iota^(-1)(Q_s) = W_s/W_a because in an exact block Z and W grow
together. For w in V_(k+1)(s), wD lies in V_k(s), so tau(Q_s) is in Q_s. If s is new, then s is a last stage of V_k (it
is new) and, since s is not an alpha (free stage), also a last stage of V_(k+1) (A-1); so there is w in V_(k+1)(s) with
w_s = 1. Then w(D - c_s) is in V_k and vanishes at s, hence lies in V_k(s-1), so tau acts on Q_s/Q_(s-1) as
multiplication by c_s. Hence the generalized eigenspace G_c of tau has dimension m_c.
(ii) [S2] Section 1 shows that tau is diagonalizable and, with rows acting on the right, S tau - tau S = S^2 on Q (A-2;
the identity DA - AD = A^2 of [S2] written in the order in which the operators act on Q). The Lemma of [SL] gives
S^2 = 0 [Q]; it applies to C and to -C, so the sign convention does not matter (A-2). Then tau S - S tau = 0, so S
preserves each G_c, and on G_c, S^2 = 0 gives rank(S|G_c) <= floor(m_c/2). Since Q is the direct sum of the G_c,
rank S = sum_c rank(S|G_c).
(iii) dim ker S <= kappa + e ([S2] Lemma 1, first paragraph of its proof [Q]). So q = dim ker S + rank S <=
kappa + e + sum_c floor(m_c/2). QED

Remarks. (1) The same structure appears in the closure model in [IP] Lemmas 4, 5 (a preserves the eigenspaces of
gamma, i = dim(M_i cap Lambda) + rank a). Lemma D is the tableau-block version, and it reads the multiplicities
directly from the nodes. (2) Positive controls from the record [Q]: the T1 counterexample of `../h1_t1/NOTES.md`
(first block of 4 at b = 3, kappa = 2, nodes 0, 1, 1, 3) has one pair, so Lemma D allows 2 + 1 + 1 = 4 with e = 1
(lam = b = 3 in [IP] Theorem 10): the bound is attained. [B] recomputed this block over Q [X]: q = 4, kappa = 2, e = 1,
eigenvalues of tau 0, 1, 1, 3, rank S = 1; and a second example (`../h1_t1/ex/cc0_2_9.json`, nodes 0, 0, 1, 1): q = 4,
two pairs, rank S = 1, e = 1, bound 5. The sharp kills of [IP] have (lam, r) = (3, 1) or (2, 2) for b = 3, so r <= pairs
requires one or two repeated nodes in the first block, as observed there (this reading was not checked; [A] Section 9:
the (lam, r) pairs depend on the stage order). (3) At the finish end (types II, III of `../growth/PROOF.md`),
D = Pi(I - C)Pi, possibly after a change of basis that keeps A strictly lower triangular and D diagonal. The change of
basis is situation (ii) of the subsection "Columns and rows together" in the section "A stronger bound from order 12 on"
of [SP] (the label `lem:hsix` cited earlier here and in `../growth/PROOF.md` no longer exists in [SP]; A-4). [P, checked
by A, Section 1]: there T commutes with C, so T^(-1) C T = C and the diagonal is unchanged; moving the stage with node 1
to the end, then transposing and reversing, permutes the diagonal and maps c to 1 - c. So the multiset of D-entries on
the relevant stages is contained in {1 - c_i}, and equal-value multiplicities are at most those of the nodes. (Check B
did not check this remark.)

## 3. Consequences for the count

### 3.1 The count with an excess budget [X]

`count_big.cpp` (copy of [CD]'s, scenario `budR` added): as "stored" of [CD], with L1 kept, and every rho new stage
beyond kappa + X in its exact block uses one unit of a budget R that holds for the whole level. By Lemma D the total
excess at one level is at most pi (the blocks of one level are disjoint, and the sum over blocks of floor(m_(c,B)/2) is at
most floor(M_c/2)). So budR with R = pi is valid for every method with at most pi such pairs (both ends: Section 2
remark 3), given that the count's other rules hold [P, checked: A Section 2 (code read: X is constant in an exact block,
so the charged amount is max(0, q - kappa - [X != 0]) <= pairs of the block), B Section 3.1].
Controls [X]: bud0 = blkhalf of [CD] and bud200 = stored for all g + h <= 16 (tables identical); bud0 at g + h <= 80
gives the same stage bounds as [CD]'s blkhalf at all 4,981 orders 20-5000; stored reproduces [CD]'s stored (3182 at
order 500, 8527 at 1000). Tables for g + h <= 40: N_R - N_0 = R for all pairs except a few small ones where
N_general is reached (R = 5: 699 of 703 pairs; R = 20: 682 of 703). [B] reproduced these with its own count (validated
against a full-state Python reference at g + h <= 14 for stored, blkhalf, bud0, bud1, bud2, bud3, bud5) at all 3,003 pairs
g + h <= 80 (stored, bud0, bud1, bud3, bud10) and all 780 pairs g + h <= 40 (bud5, bud20), and found N_R > N_general
nowhere; it also checked that the table g + h <= 80 is large enough (forbidding pairs outside it does not change S_lb at
any order 20-5000) [X].

Stage lower bounds S_lb(p) (`bounds_big.py`, table g + h <= 80; `logs/bud_table.log`) [X, reproduced by [B]; conditional
on the rules of [G13] holding for every pair (g,h) and on Lemma D at both ends, the same condition as the extended-table
bounds of [CD]; and, for the rows pi = 0, 1, 2, 3, 5, 10 as bounds for the class of methods with at most pi pairs, also
conditional on every rule of the full count (the [G13] rules, the "stored" caps, the special rules and floors of
`bounds_big.py`) using minimality only through the spanning properties that the reduction of `lem:min` provides inside
the class, which is not checked (A-6). Without that, the rows are valid for the global minimum when it has at most pi
pairs, which is a different statement. The asymptotic result of 3.2 does not depend on this.]

| p | 40 | 50 | 60 | 80 | 100 | 150 | 200 | 300 | 500 | 1000 | 2000 | 5000 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| general (stored) | 106 | 143 | 178 | 259 | 351 | 604 | 890 | 1556 | 3182 | 8527 | 23199 | 88524 |
| pi <= 10 | 106 | 143 | 178 | 259 | 354 | 634 | 974 | 1788 | 3852 | 10867 | 30611 | 120212 |
| pi <= 5 ([B]) | 106 | 143 | 179 | 269 | 367 | 664 | 1012 | 1841 | 3931 | 10995 | 30799 | 120535 |
| pi <= 3 | 106 | 143 | 181 | 273 | 374 | 676 | 1028 | 1863 | 3964 | 11047 | 30877 | 120665 |
| pi <= 2 ([B]) | 106 | 143 | 183 | 275 | 378 | 682 | 1036 | 1875 | 3980 | 11073 | 30916 | 120730 |
| pi <= 1 | 107 | 143 | 185 | 278 | 383 | 688 | 1044 | 1887 | 3996 | 11099 | 30955 | 120795 |
| distinct nodes (pi = 0) | 108 | 144 | 187 | 282 | 388 | 695 | 1052 | 1898 | 4012 | 11125 | 30994 | 120860 |

First order above the general count: 38 (pi = 0), 40 (pi = 1), 42 (pi = 2), 44 (pi = 3), 60 (pi = 5), 84 (pi = 10)
[X, B]. The bounds are never below the general count at any order 20-5000, but they are not above it at every later order
(B-1): they equal it at p = 47, 48, 49 for pi = 0 (133, 136, 140), at 47-51 for pi = 1, at 47-55 for pi = 3, and at 91-97
for pi = 10 [X, B]; the equality ranges for pi = 2, 5 were not listed. For p <= 100, the published table
`figures/lower_bounds.txt` uses further special proofs at single orders; only the count rows are compared here. Fits
a p^(3/2) + b p + c over [1000, 5000] [N]: a = 0.3336 (pi = 0), 0.3337 (1), 0.3339 (3), 0.3348 (10), 0.2353 (general);
[B] obtained the same values and a = 0.3335, 0.3336, 0.3338, 0.3345, 0.2353 over [2000, 5000]. budR for R >= 30 exceeded
the 16 GB cap at g + h <= 80 (not needed, given N_R = N_0 + R).

### 3.2 The constant 1/3 for distinct nodes [P, checked twice]

Status: (a) and (b) checked by [A] (Sections 3, 4), which wrote out the grouping with explicit constants (below); [B]
read (a) and (b) and found no error ([B] Section 4) and obtained a = 0.3334 [N] from the DP on the closed form of (a).

*Class (A-5).* The framework (Sections 1-2 and [S2], [SL]) assumes a generalized tableau with the fewest stages among all
generalized tableaux of order p ([SP] Section 2). A method with distinct nodes need not be one, and the global minimum may
have equal nodes. But the reduction in the proof of `lem:min` of [SP] replaces C by its restriction to an invariant
subspace (columns) or by its action on an invariant row space, diagonalized; each eigenvalue of the restriction has
multiplicity at most its multiplicity in C. So, starting from an explicit method of order p with s stages and pairwise
distinct nodes and reducing (columns, then rows, repeating while n drops), one gets a generalized tableau of order p with
n <= s stages, both spanning properties of `lem:min`, and pairwise distinct nodes (in general: pi does not increase).
Every fact used here uses minimality only through these spanning properties ([A] Section 5 lists them: (F1), `lem:end`
(b), (F2) through fact (b) of "Columns and rows together", the type II change of basis, the reflection; `lem:sep`, (F4),
[S2] Section 1 and Lemma 1, N >= min(k, p - k), Lemma D and the cut use only the order conditions). Hence the bounds below
hold for S_dist(p) and S_pi(p).

(a) *Per level* [P]. With distinct nodes, the new stages at level k number at most B(g,h) = g^2 + gh + 3g + 2h + 1.
Proof: kappa rises by one at a new alpha and falls by one at a down stage, and kappa >= 0 while U_k != 0, so there are at
most g down stages. The exact blocks are separated by the alphas, betas and down stages (a down beta counted once), so
there are at most 2g + h + 1 of them. The block after the i-th alpha has kappa <= i, the block after the j-th down stage
has kappa <= g - j, the block after a beta has kappa <= g, and the first block has kappa = 0. So the sum of kappa over
blocks is at most g(g+1)/2 + g(g-1)/2 + gh = g^2 + gh. Add e <= 1 per block (Lemma D) and at most g + h new alphas and
betas. (The DP gives exactly g^2 + gh + h - 1 for 10 <= g, h, g + h <= 80, [CD] 1.4; [B] confirmed this at all 1,891
pairs with g, h >= 10 and the bound B(g,h) at all 3,160 pairs g + h <= 80 [X]. [A]: a DP over all event sequences of
exactly this model, e = 1 in every block, equals B(g,h) at every g + h <= 24 [X], so the hand argument has no slack in its
own model.) With pi pairs, Lemma D adds at most pi per level: k - pi <= B(g_k, g_(k+1)).

(b) *Over levels* [P; written out by A, Section 4]. Fix pi >= 0 (pi = 0 for distinct nodes). At every level k >= 1 with
2(k+1) <= p (columns; 2(k+1) <= p - 1 for rows), with m = k - pi >= 1:

  m <= B(g_k, g_(k+1)).   (*)

Call k *down* if g_k >= g_(k+1), *up* otherwise.
- Down: m <= 2g^2 + 5g + 1 < 2(g + 5/4)^2, so g_k > sqrt(m/2) - 5/4.
- Up: g <= (s - 1)/2 with s = g_k + g_(k+1), so B = gs + 2s + g + 1 <= s^2/2 + 5s/2 + 1 < (s + 5/2)^2/2, hence
  g_k + g_(k+1) > sqrt(2m) - 5/2. (No case distinction on the size of s is needed; [B] Section 4.)
(Both inequalities checked at the worst k = B(g,h) for all 0 <= g, h <= 400 [X, A].)
Partition the indices k = pi + 1, ..., K - 1 into groups: each maximal run of up indices a, ..., b - 1 together with the
following (down) index b, and every remaining down index alone. Write f(k) = sqrt((k - pi)/2).
- Down index alone: g_k > f(k) - 1.25.
- Run a, ..., b: the pair (a, a+1) has g_a + g_(a+1) > 2 f(a) - 2.5 >= f(a) + f(a+1) - 2.5 - 0.30 (since
  f(a+1) - f(a) <= 1 - sqrt(1/2) < 0.30); each single j = a+2, ..., b has j - 1 up, so g_j > g_(j-1) and
  g_j >= (g_(j-1) + g_j)/2 > f(j-1) - 1.25 >= f(j) - 1.55.
- End: a run reaching K - 1 is cut there; the pair and the singles still apply, except when the run is the single index
  K - 1, where only g_(K-1) >= 0 is used, a shortfall of less than sqrt(K/2).
So every index loses less than 1.62 against f(k), and

  d_K >= L_pi(K) := sum_{k=pi+1}^{K-1} sqrt((k - pi)/2) - 1.62 max(K - pi - 1, 0) - sqrt(K/2).

With pi = 0 and the integral bound, L_0(K) >= (sqrt 2/3)(K - 1)^(3/2) - 1.62 K - sqrt(K/2). [X, A]: the exact minimum of
sum g_k under (*) alone (DP over integer sequences, K <= 2500) is >= L_pi(K) for every K <= 2500 and pi = 0, 3, 10, 50,
and its fit over K in [625, 2500] has leading coefficient 0.4715 (pi = 0) against sqrt(2)/3 = 0.4714 [N]: nothing more
can be obtained from (*) alone.

(c) *Stage bound* [P]. For p = 2q the cut of Corollary 2 of [SL] gives n >= q + 1 + d_q + dh_(q-1) (A-7; this note had
q instead of q + 1, which is harmless), with d_q >= L(q) at the start end and dh_(q-1) >= L(q-1) at the finish end (levels
k <= q - 1 for columns and k <= q - 2 for rows); for odd p = 2q + 1, n >= q + 1 + d_q + dh_q. Hence

  S_dist(p) >= p^(3/2)/3 - 1.12 p - O(p^(1/2)),

and with pi pairs, since sum_{k<=K} (sqrt(k) - sqrt(k - pi)) = O(pi^(3/2) + pi K^(1/2)),

  S_pi(p) >= p^(3/2)/3 - O(p + pi p^(1/2))   (A-7),

so the constant is 1/3 when pi = o(p). The value 1/3 agrees with the fits of 3.1 [N].

Not claimed: any statement about the upper constant for methods with distinct nodes. (The distinct-node pipeline of
`../quadratic/construct/` has the constant 0.943 per k^(3/2) for one-end systems [Q, CD 2.1]; whether full methods
with distinct nodes reach 2/3 p^(3/2) was not checked.) Not claimed either: anything for the record explicit methods,
which have equal-node pairs (Summary item 4).

## 4. The general case (equal nodes allowed): what remains

- By Lemma D, the count's extremal pattern (h blocks of about 2g at kappa = g, plus ascent and descent) needs about
  g^2 + gh equal-node pairs inside exact blocks **at each level** k, that is about k/2.
- [P, from the definitions; confirmed by A Section 6] A chain pair (two stages at one node, functionals psi o J and psi,
  as in lem:opening and the chain moves of `../game_search/`) has S f_2 = f_1, so it gives rank 1 to S at every level at
  which both stages are new and in one exact block, an interval of up to H - L levels. In the data, every one of the 19
  blocks with an equal-node pair has rank S = number of pairs [M, A and B].
- [H] (A-8) Summed over levels, the needed excess is about p^2/16, and the pairs available (at most s/2, intervals of length
  about sqrt p; this length is an average, about p^2/8 incidences (stage, level at which it is new) per end over about
  c p^(3/2) stages, not a bound) could in principle supply it. So, as a reading of these counts, **counting pairs alone
  does not move the general constant** [H].
- What is proved is narrower [P]: budR uses a per-level budget pi, and Lemma D gives no per-pair bound on the number of
  levels at which one pair produces excess.
- Excess, not rank, is what costs: a pair contributes excess only where dim ker S = kappa + e as well. A statement of
  the form "one equal-node pair produces excess at O(1) levels" (or at O(p^(1/2 - eps)) levels) would give a = 1/3
  for all methods [H]. Not tested beyond Section 1 (one excess block in 1,829). Such a statement is also what would
  matter for the record explicit methods, which have pi = 3-5 (orders 12-19) and 10-15 (orders 33-38) equal-node pairs
  (Summary item 4).
- The data (Section 1) are consistent with such a statement but come from heuristic constructions.

## 5. Files and reproduction

Laptop (each under one minute unless stated): `python3 -B blocks.py PLAY.json v` (event strings);
`python3 -B summ_blocks.py FILES` (40 s for all files); `python3 -B lemD_test.py FILES` (2 min, run once);
`python3 -B fromsys.py PLAY.json` (orders and admissibility check). `env.py`, `linalg.py` are copies of
`../constants_diag/game/` (unchanged; `linalg.py` identical to `../game_search/linalg.py`); `count_big.py` copy of
[CD]'s; `count_big.cpp`, `bounds_big.py` copies with the scenario budR added.
Workstation (folder `rk_block_count/realization/block_count` in the home directory, with copies of `count10.py`,
`count13.py`, `count.py`, `count_own.py`, `bounds.py` at their relative places): `g++ -O2 -std=c++17 -o count_big
count_big.cpp -lpthread`; `run_bud.sh CORE 80 2500 bud0 stored bud1 ...` (about 1-3 min and 2-10 GB per scenario);
`run_adv.sh CORE PLAY "k" NBETA "seeds" mmax NF NE PREP jA` (adversary; uses an existing venv with numba).
Results: `res/*.json` (tables, d_K, S_lb(p) for p = 20..5000), `logs/`.
The checks' programs and logs (operators S and tau built from (A, C, eta) on every block; independent count; DP for the
grouping) are in `../checks/block_count_a/` and `../checks/block_count_b/`, with reproduction commands there.

## 6. Status of the adversary's positive control and open items

- Positive control of the adversary: `run_adv.sh 42 wm38.json 35 0 "1 2 3" 2 3 400 2 -194`: q = 10 > kappa = 8, 3 pairs,
  in all three seeds (Section 1.3).
- Checks: 3.2(a) agrees with the DP table (bud0 <= g^2 + gh + 3g + 2h + 1 for all g + h <= 80 [X]); min(N_R, N_general)
  = min(N_general, N_0 + R) for all g + h <= 40, R = 5, 20 [X]. Both independent checks are done ([A], [B]); Lemma D,
  Remark 3 (by [A] only), the budR rule, 3.2(a) and 3.2(b) hold, with the corrections of Section 7.
- Open: whether every rule of the full count holds for the class-minimal tableau (A-6; needed for the 3.1 rows as bounds
  for distinct-node methods, not for the asymptotic statement of 3.2); real tableaux (the stored exact methods are given
  as long decimals of algebraic numbers, so the block analysis would be numerical; not done); the general case and the
  record (confluent) methods (Section 4); Remark 2's reading of the [IP] examples (not checked).

All workstation runs have finished; their logs are copied to `logs/ws/` (budget runs: `c40*.log`, `c42*.log`;
bud30 and bud100 stopped at the 16 GB virtual-memory cap, as expected and not needed).

[H] An implication of the positive control for the general case: excess blocks are possible where the levels above k
still have slack, as near the top level of a one-end system. In a method of order p the relevant one-end levels go up
to about p/2, so such blocks may occur at the last few levels; whether the number of affected levels grows with p is
the question of Section 4.

## 7. Corrections applied (2026-12-12)

From check A (`../checks/block_count_a/CHECK.md`, Section 8):
- A-1: Lemma D step (i) now says why w in V_(k+1)(s) with w_s = 1 exists (new => last stage of V_k; not an alpha => last
  stage of V_(k+1)).
- A-2: step (ii) writes the relation as S tau - tau S = S^2 (rows acting on the right) and notes that the Lemma of [SL]
  applies with C or -C.
- A-3: "node c" -> "D-entry c" in Lemma D and in the definition of pairs (finish end: 1 - node, same multiplicities).
- A-4: Remark 3 cites situation (ii) of "Columns and rows together" in [SP] instead of the missing label `lem:hsix`; the
  remark is marked as confirmed by A.
- A-5: the class of methods is stated (Section 3.2, Summary item 3): the reduction of `lem:min` stays in the class of
  distinct-node (at most pi pair) tableaux and gives the spanning properties; notation S_dist(p), S_pi(p).
- A-6: the 3.1 rows for pi = 0, 1, 2, 3, 5, 10 are labeled conditional on every rule of the full count holding for the
  class-minimal tableau (Section 3.1, Summary item 3, Section 6).
- A-7: cut n >= q + 1 + d_q + dh_(q-1); explicit constants S_dist(p) >= p^(3/2)/3 - 1.12 p - O(p^(1/2)) and
  S_pi(p) >= p^(3/2)/3 - O(p + pi p^(1/2)); 3.2 and Summary item 3 relabeled [P].
- A-8: Section 4 keeps [P] for the rank-1 statement and labels "counting pairs alone does not move the general constant"
  and the "intervals of length about sqrt p" estimate [H]; the narrower proved statement is added.

From check B (`../checks/block_count_b/CHECK.md`, Section 5):
- B-1: "larger than the general count from order 38 on" replaced: at least the general count at every order 20-5000, larger
  at every order >= 38 except 47-49 (equal: 133, 136, 140); the equality ranges for pi = 1, 3, 10 (47-51, 47-55, 91-97) are
  in Section 3.1.
- B-2: e is stated exactly (e = dim ker(S on W_b) = dim(W_b cap <e_1>)); the count uses e <= [X(b) != 0]; data: e = 1 in
  19 of the 113 blocks with X(b) != 0, and e = 0 whenever X(b) = 0.
- Additions from B: rows pi = 2, 5 in the 3.1 table (first above the general count at 42 and 60); rank S = number of pairs
  in all 19 blocks with an equal-node pair; qr10, qr11 analyzed modulo P; the table-range check; fits over [2000, 5000].

Also added (supervisor's instruction, 2026-12-12): Summary item 4 and the end of Section 4 on the record explicit methods
being confluent.
