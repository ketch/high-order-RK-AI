# The one-end game, second round: the plays of the record finish ends, and a warm-started search

Date: 2026-12-11. One AI agent. **Checked twice**: `../checks/game_search2_a/CHECK.md` (check A: the exact lifts
at k = 8, 9, 10 with an independent verifier, the opening and its transfer, and k = 11, 12 modulo P and modulo two
further primes each) and `../checks/game_search2_b/CHECK.md` (check B: all 41 stored plays modulo P, five joins, the
finish-end plays, the diagnosis). Both: holds with corrections. Corrections are marked inline "[corrected, check A]"
or "[corrected, check B]"; no upper bound N(k) changes. Labels: [P] proved here (short argument); [M] exact computation
modulo the prime P = 2147483579 (an upper bound on N(k) that still needs lifting to characteristic 0); [X] exact
computation over Q or a number field; [N] numerical (high-precision floating point, rank from a gap); [Q] quoted;
[H] hypothesis.

Notation as in `../game_search/NOTES.md`, Section 0, and `../growth_measure/NOTES.md`, Sections 1-2: a system
(A, C, eta) on stages s = 1..n with nodes c_s; J = integration from 0; t = multiplication by t; E_k, F_k; U_j and
u_j = dim U_j; a stage has an order h_s and a functional nu_s (Lemma A there); N(k) = least number of stages of a
system admissible at k; d_k = N - k - 1. A move chain(y, m, H, Lc) adds m stages with node y and orders H..H+m-1.
Lc > 0 makes the functional annihilate U_(Lc-1), so the stage is useful only at levels >= Lc. A stage is *useful at
level j* if it lowers u_j. The *finish end* of a tableau (A, b, c) is the system with:
- the stages in reverse order;
- A' = reversed A^T;
- nodes c' = 1 - c;
- eta = reversed b.

It is the start end of the reflected method.

## 0. Results

| k | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 24 | 29 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| best before, `../game_search` [M] | 21 | 25 | 29 | 34 | 39 | 46 | 50 | | 61 | | 73 | | 87 | | 114 | 154 |
| least over the record finish ends [N] (`../end_profiles`) | 20 | 24 | 29 | 34 | 39 | 45 | 52 | 60 | 70 | | | | | | | |
| **this search: warm start from the exact opening** [M] | **20** | **24** | **28** | **33** | **38** | **43** | **48** | 54 | **59** | 66 | **72** | 79 | **85** | 93 | 114 | **152** |
| of these, rebuilt exactly over a real number field [X] | **20** | **24** | **28** | | | | | | | | | | | | | |

The finish-end row is N = d_k + k + 1, from the table of `../end_profiles/NOTES.md`, least over orders 20-32.
[corrected, check B] The entries at k = 14, 15, 16 were given as 51, 59, 69; with d_14 = 37, d_15 = 44, d_16 = 53
they are 52, 60, 70. At order 30, d_15 = 44 rests on a direction of relative size 3.6e-33 (Section 1).

[added; not covered by checks A and B, verified by the supervisor with check B's verify_c.py — see commit] k = 29:
the warm-started beam (B = 20, seed 1, macro lengths 2-6, 86 min) found a system with **152 stages** [M] (before 154).
The author's verifier gives dim E_29 = 152, admissible at 29, A eta = C eta, and d_29 = 122 (`logs/wm29.log`,
`res/wm29.json`). Modulo P only; not lifted (it uses layer moves).

- **k = 8, 9, 10 [X]:** systems with 20, 24 and 28 stages, admissible at 8, 9 and 10. They are exact over K = Q(T)
  (k = 8, 9) and over a quadratic extension L = K(s) (k = 10); both fields have real embeddings (Section 4). So
  **N(8) <= 20, N(9) <= 24 and N(10) <= 28 for real systems.** Before: 21 [X], 25 [M] and 29 [M].
- **k = 11-20 [M]:** one stage fewer than before at k = 11, 12 and 18, two at k = 14, 16 and 20, three at k = 13;
  equal at k = 24. k = 21: 93 stages (15 min, B = 20; no earlier value). k = 29: 152 stages, two fewer than before
  (B = 20, macro lengths 2-6; [added; not covered by checks A and B, verified by the supervisor with check B's
  verify_c.py — see commit]).
- **Lower bounds.** d_8 >= 11 and d_9 >= 14 are proved for the ends of tableaux with the fewest stages [Q]
  (`../checks/end_profiles_a/CHECK.md`, correction 1). They are not proved for all admissible systems, so N(8) = 20 and
  N(9) = 24 are *not* established.
- **Joined counts for linear problems** (ordinary tableaux, modulo P, Section 5) drop by 2 to 8 stages at orders 32-42
  [corrected, check B: by 2 at order 38, 146 -> 144], for example 107 at order 32 (before 111). At orders 27-31 they
  are below the record methods for all trees (81, 86, 91, 96, 102 against 83, 88, 94, 100, 107), which solve a
  different problem. [corrected, check B] These are bounds for linear problems modulo P only: every join uses a part
  with k >= 11, which is not lifted, so none of the joined counts is established over R.

## 1. The plays of the finish ends (`play.py`) [N]

**Method.** `play.py METHOD p [K] [dps]` builds the finish end in mpmath (130 digits) and the closure of (eta, 1) under
(A', J) and (C', t). For each stage m it reports:
- its order h_m: the largest j at which m is not a pivot of F_j in the stage order (Lemma A(i));
- its node class;
- the dims u_j after it;
- the rank of X(y) = J U_(H-1) + (t-y) U^(y)_(H-1) at its node, against a random node (a single-stage special node
  if lower).

**Rank gaps.** At orders 20-29 the smallest kept value is at least 1e-11 against 1e-46 rejected; at orders 30-32 it is
1e-35 against 3e-51 (`logs/play*.log`). The d-sequences equal those of `../end_profiles/NOTES.md` at all 13 orders.
An earlier run at 100 digits gave d_15 = 43 at order 30 and d_16 = 52 at order 32: a residual of 5e-31 fell below its
tolerance 1e-30. At 130 digits (tolerance 1e-39) the values are 44 and 53, as in end_profiles.
[corrected, check B] Check B's independent code (pivoted Gram-Schmidt) also gives d_15 = 44 at order 30, but on a
direction of relative size 3.6e-33 (a threshold of 1e-30 gives 43), and the order-30 method file has 80 digits. So
this entry is weak and keeps the caveats of `../end_profiles/NOTES.md`.

**The first 26 stages.** Notation: stage:order, c = new node class, R = repeat of the node of that class, * = special
node, [L-H] = levels where the stage is useful.

    order 20: 1:10 | 2:1 [1] | 3:2 [2] | 4:3 c3 [2-3] 5:4 R3 [3-4] | 6:4 c4 [3-4] 7:5 R4 [4-5] | 8:5 [4-5] | 9:6* [5-6] |
              10:6 [5-6] | 11:7* [6-7] | 12:7 c9 [5-7] | 13:8* c10 [6-8] | 14:8 R9 [6-8] | 15:9 R10 [7-9] | 16:8 c11 [7-8] |
              17:9 [7-9] | 18:9 R11 [8-9] | 19:9 [8-9] | 20:9 [8-9] | 21-24: 10 [9-10] | 25, 26: 10 [10]
    order 23: as order 20 up to stage 13; then 14:8 R10 [6-8] and 15:9 R9 [7-9] (pairs (12,15) and (13,14)),
              16:8 [7-8], 17-19: 9, 20:10* [8-10], 21:10* [9-10], 22-24: 10, 25-26: 11
    orders 28, 32: as order 23 up to stage 23 (order 32 has the pairs of order 20); then 24:11* [9-11], 25:11* [10-11], 26:11

**The shared opening.** All four plays (and all 13 orders 20-32) share the first 15 stages:
- orders 1, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9 after the start stage;
- two consecutive equal-node pairs, (4,5) and (6,7);
- special single nodes at stages 9, 11 and 13;
- two *interleaved* equal-node pairs among stages 12-15, with node pattern w, p, w, p or w, p, p, w.

This is the designed opening of `../moderate/explicit20to22/NOTES.md` (E20), Sections 3-4, verified exactly in
`../checks/orders20_23_exact/` [Q]. Checker A of end_profiles identified it independently
(`../checks/end_profiles_a/CHECK.md`, item 4). U_8 = 0 after stage 20 and U_9 = 0 after stage 24: 20 and 24 stages, so
d_8 = 11 and d_9 = 14 [N].

**Per-order counts.** For orders 1-11, the finish ends of the larger record methods (for example order 32) have
1,1,1,2,2,2,2,3,4,4,4 stages per order [corrected, check B: at order 20 the end distorts the last order, 1,1,1,2,2,2,2,3,5
for orders 1-9]. The old best plays have 1,1,1,2,2,2,3,3,3,4,4. So the record is better at order 7 and worse at order 9.

**Stages useful at three levels.** Every stage of the stretch 12-17 is useful at three levels ([5,7], [6,8], [6,8],
[7,9], [7,8], [7,9]). In the beam systems a stage is useful at 2-3 levels (`../game_search/NOTES.md`, Section 4).
Stage 11 is useful only at levels 6-7, although U_5 is not yet 0 (u_5 = 1 from stage 10 to stage 11). The opening keeps
U_5 = <v0> and U_6 = <v0, t v0, J v0> (the "type A" state of E20), so that stage 12 can kill U_5, U_6 and U_7 at once.

## 2. Why the beam search missed it [N], [M], [H]

The search has every *single* move type used here:
- fresh nodes;
- single-stage special nodes;
- consecutive equal-node chains with a special node (the opening);
- repeated nodes;
- the restriction Lc.

What it lacks is **coordination between moves several stages apart.** Two coincidences are needed.

1. **Stage 11** (order 7, Lc = 6) needs a node at which the rank of X(y) drops *and* the rank of the augmented matrix
   [X(y); U_5] drops. In the record [N] (`PLAY_LOCUS` in `play.py`, the locus of det(L X(y) R) for random L, R):
   - with Lc = 0, the rank drops before stage 11 are at y = 0, at the node of stage 10, and at the node of stage 11
     (1.5566);
   - with Lc = 6 the generic rank is 7, and its only drop (to 6) is again at 1.5566.

   **Template replay.** `tplay.py` and `tsolve.py` replay the record's template in the modular game: the same orders,
   node classes and useful levels, with the dims u_0..u_k required to equal the record's after each stage. The replay
   reaches stage 10 with the record's dims and with the record's *generic-rank signature*: the ranks of
   J U_(H-1) + (t-y)U_(H-1) + U_(Lc-1) for all H and Lc at a random y. Then stage 11 is impossible. At the unique special
   node of X the augmented rank stays 7, and the functional is useless at level 7. A depth-first search over all
   candidate moves that keep the record's dims and signature found no continuation past stage 11 among the candidates
   it tried [M]. [corrected, check B] The search is not exhaustive (fresh nodes are random), and the number of dead
   ends depends on the seed and the running time: the count of 37 dead ends given here before has no log, and check
   B's reruns of `diag_dfs.py` (seeds 1 and 2, 20 minutes each) found about 34,000 dead ends at stage 11.

   **Lookahead.** The coincidence *can* be produced by making the node of stage 10 a parameter lambda (`la.py`). The
   obstruction delta(lambda) is the determinant of the projected augmented matrix at the special node of stage 11.
   Reconstructed from values modulo P, it is a rational function of degree (7, 7), and its roots give states in which
   stage 11 exists. The node of stage 8 also works (degree (8, 8), 4 roots modulo P). [corrected, check B] So does
   the functional of stage 8 (degree (8, 8), 2 roots modulo P). The functionals of stages 2, 4-5, 6-7, 9 and 10,
   varied on random lines, do not change delta (degree 0); for the functional of stage 3 and the node of stages 6-7
   the reconstruction failed, so no conclusion (`logs/dbg5.log`) [M].
2. **Stage 14** (repeat of the node of stage 12, order 8, Lc = 6) is the equation (*) of E20: the opening parameter
   at a root of the quintic 216k^5 - 738k^4 + 723k^3 + 72k^2 - 346k + 48. In the replay with lookahead, the
   functionals of stages 11, 12 and 13 do not change this obstruction (degree 0); [corrected, check B] the scan over
   the node of stage 12 gave "None" in every attempt, so it is inconclusive, not degree 0 (`logs/ts8_20.log`). If
   that node does not change it either, the obstruction depends on the opening (stages <= 11), together with
   condition 1: that is two parameters, which a one-parameter lookahead does not handle. I did not build a two-parameter version.

**Pruned beams.** Beams pruned to the record's d-profile (`search2.py` with GS_TARGET = 0,1,2,3,5,7,9,11) found no
system: at k = 8 with B = 20 and B = 60, and at k = 9 with B = 60 (`logs/t8_B*.log`, `logs/t9_B60.log`). So with the
search's moves and random choices the record is not reachable [M]. [corrected, check B] That the reason is the two
coincidences, not the width of the beam, is an interpretation [H]: the pruned beams and the template replay are
consistent with it but do not exclude other obstructions or other routes to 20 stages at k = 8. The warm start of
Section 3, which then finds 20 stages at k = 8, is the stronger evidence that the opening is what the beam lacked.

## 3. The fix: warm start from the exact opening (`transfer.py`, `warm.py`)

The beam starts from the 15-stage opening itself, instead of learning the coincidences.

**Transfer [M].**
- The exact opening of `../checks/orders20_23_exact/` (`op20.json`, written by its `dump.py`) lies in Q(k, T), with
  quintic(k) = 0 and T^2 = disc(k).
- Modulo P the quintic has the root k0 = 516618248, and disc(k0) is a square (T0 = 1541377708). Reducing all entries
  gives (A, c, z) modulo P with A z = C z.
- `play_mod` computes the orders and functionals of the stages from the pair matrices [poly | column]. A partial system
  needs no admissibility: a row of order j is a kernel vector (r, -nu) of the pair matrix at level j.
- `to_state` loads the stages into env.State with add_stage, which re-checks Lemma A at every stage.
- Result: orders 1, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, as in the record, and u_7, u_8, u_9 = 2, 5, 8 after 15
  stages, as stated in E20, Section 3 ("u_9 is in fact 8").

**Beam [M].** `warm.py` runs the unchanged beam of `../game_search/search.py` (copied as `search2.py`) from this state:
- chains m <= 3, all earlier nodes, 2 fresh nodes, special nodes, Lc in {0, H};
- from k = 11 on, layer and J-chain macro moves of lengths 2-5 (GS_MACRO = 2,3,4,5; 2-6 at k = 29).

| k | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B = 20 [M] | 20 | 24 | 28 | 34 | 39 | 43 | 49 | 55 | 61 | 66 | 72 | 79 | 85 | 114 |
| B = 60 [M] | | | 28 | 33 | 38 | 43 | 49 | 54 | 59 | 66 | 72 | | 85 | |
| B = 120 [M] | | | | | | 44 | 48 | | 59 | | | | | |
| time, B = 20 | 0.5 s | 3 s | 7 s | 18 s | 33 s | 54 s | 84 s | 2.1 min | 3.2 min | 4.4 min | 6.2 min | 8.4 min | 11 min | 29 min |
| before [M] | 21 | 25 | 29 | 34 | 39 | 46 | 50 | | 61 | | 73 | | 87 | 114 |

**Checks and seeds.**
- Every system was verified by env.verify from (A, C, eta) alone: dim E_k = number of stages, admissible at k,
  A eta = C eta.
- k = 10, seeds: 28 stages with seed 1 and in 7 of the 8 runs at B = 20 with seeds 2-9 and in 2 of the 4 runs at B = 60 (seeds
  10-13); 29 in the rest. With special = 2 ("rational mode") the result is 29.

**d-sequences (d_0..d_k) [M]:**
- k = 10: 0,0,1,2,3,5,7,9,11,14,17;
- k = 14 (49 stages): 0,0,1,2,3,5,7,9,11,14,18,22,26,30,34;
- k = 16 (59): 0,0,1,2,3,5,7,9,11,14,18,22,26,30,34,38,42;
- k = 20 (85): 0,0,1,2,3,5,7,9,11,14,17,20,25,30,34,38,43,48,53,58,64.

**Per-order counts.** At k = 16 they are 1,1,1,2,2,2,2,3,4,4,4,4,4,4,4: after the opening, the value 4 is held for
seven orders. At k = 20 they are 1,1,1,2,2,2,2,3,3,3,5,5,4,4,5,5,5,5,6.

**Moves at k = 16, after the opening:**
- 8 fresh single stages;
- 10 special single stages;
- 3 repeated-node stages;
- 7 layers.

[H] The opening gains 1 stage at k = 8, 9, 10 (20, 24, 28 against 21, 25, 29) [corrected, check B: "2 stages" before]. From the improvements at k = 13-20 (1-3 stages), the gain seems to
persist but not to grow. Nothing here bears on the leading constant.

## 4. Lifting [X] (`lift.py`, `qe.py`)

**The field K.** g is the minimal polynomial of T (degree 10). It is the resultant of the quintic and T^2 - disc(k),
and it is irreducible by sympy's factorization. Then K = Q(T) = Q[x]/(g), and k is a polynomial in T^2 (found by linear
algebra in Q(k)):

    g = x^10 - (286665064465/38894150656) x^8 - (10760235057/77788301312) x^6 - (78283548333/9723537664) x^4
        + (9384034232475/77788301312) x^2 - 107765791875/1215442208

Its real roots are +-0.8948, +-1.5228 and +-2.6942, so K has 6 real embeddings.

**The opening over K.** The 15 opening stages are converted to K. Their orders and functionals are computed over K by
exact elimination (`play_exact`, the same algorithm as `play_mod`). They are loaded into the QState of
`../game_search/env_q.py` (number-field mode, `nf.py`), and add_stage re-checks Lemma A.

**The later moves.** The moves after the opening are replayed as in `replay_q.py`:
- fresh nodes: random small rationals;
- repeated nodes;
- special nodes: roots in K of a degree-1 locus (`special_nodes_nf`).

If the locus of a special move is an irreducible quadratic y^2 + a y + b over K, `qe.py` adjoins s = sqrt(D),
D = a^2/4 - b. The replay then continues in L = K(s); QE is a subclass of nf.NF, so the generic elimination is unchanged.

[corrected, check A] `lift.py` and `qe.py` do not test that this quadratic is irreducible (`special_nodes_nf` returns
only roots of degree-1 loci, and `qe.py` inverts u^2 - v^2 D without checking that L is a field). At k = 10 it is
irreducible, so L is a field of degree 20, by check A's argument [P] with an exact computation [X]
(`../checks/game_search2_a/dsq.py`): D lies in Q(T^2) = Q(k). If sqrt(D) = a + bT with a, b in Q(k), then 2ab = 0, so
D or D T^2 would be a square in Q(k). For both, the minimal polynomial m over Q has degree 5 and m(y^2) is irreducible
of degree 10, so neither is a square. (The norm of D from K to Q is a square, because D lies in a subfield, so the norm
test does not decide this.) Check A also confirmed D > 0 at all 6 real roots of g by exact interval arithmetic
(D = 1.7506, 0.6101, 0.2395 at +-2.694, +-1.523, +-0.895) [X].

**Verification.** `env_q.verify` checks dim E_k, admissibility at k and A eta = C eta from (A, C, eta), exactly over the
field.

| k | modular source | stages | field | verified exactly | time |
|---|---|---|---|---|---|
| 8 | `res/w8.json` | 20 | K | dim E_8 = 20, admissible at 8, A eta = C eta | 4 s |
| 9 | `res/w9.json` | 24 | K | dim E_9 = 24, admissible at 9, A eta = C eta | 15 s |
| 10 | `res/w10_s3_B20.json` | 28 | L = K(s), D > 0 at all 6 real embeddings of K | dim E_10 = 28, admissible at 10, A eta = C eta | 3.2 min |

**Real systems [P].** Every condition checked is an equality, or the non-vanishing of an element of the field. Both are
preserved by a field embedding into R. The nodes lie in the field, so they are real. So each real embedding (6 of K,
12 of L) gives a real system with the same counts.

**Not lifted.**
- k = 11 (33 stages, chain moves only): a special move has a cubic locus over K (`logs/lift11.log`).
- k = 13 (43 stages): after one quadratic extension, a second special move needs another quadratic extension
  (`logs/lift13.log`). That needs a tower, which `qe.py` does not support.
- The systems with layer moves (k = 12, 14-24): `env_q.py` has no layer move.

## 5. Joined counts for linear problems (Section 6 of `../game_search/NOTES.md`) [M]

By the joining theorem (Theorem 2 and Corollary 3 of `../quadratic/construct/NOTES.md`),
S_lin(e + e' + 2) <= N(e) + N(e'). I ran checker B's `join_b.py` (`../checks/game_search_b/`) unchanged on pairs of
the systems above. It builds the joined system modulo P and tests b w(A,C) z = int_0^1 w(J,t)1 for all words up to
length p (true up to p-1, false at p). If needed it removes zero entries of z, giving an ordinary tableau.

**Scaling.** All systems share the opening, which has nodes 0 and 1, so the two parts had common nodes, and join_b
refused them ("common node with nonzero coupling"). I therefore applied t -> alpha t to both parts (`scale.py`:
A -> alpha A, nodes -> alpha nodes). This keeps admissibility at k [P]: the polynomial of a word w is multiplied by
alpha^|w|, and the column by the same factor. I used alpha = 7919 for the first part and 104729 for the second. Then
there are no common nodes, no zero entries of z, and no extra stages (`logs/joins*.log`).

| order p | parts (e, e') | stages, ordinary tableau [M] | before (`../game_search`, checker B) [M] | best known method of order p (all trees) [Q] |
|---|---|---|---|---|
| 25 | (10, 13) | 71 | | 71 |
| 26 | (11, 13) | 76 | | 76 |
| 27 | (12, 13) | **81** | | 83 |
| 28 | (13, 13) | **86** | | 88 |
| 29 | (13, 14) | **91** | | 94 |
| 30 | (14, 14) | **96** | | 100 |
| 31 | (13, 16) | **102** | | 107 |
| 32 | (14, 16) | **107** | 111 | 118 |
| 33 | (15, 16) | **113** | | |
| 34 | (16, 16) | 118 | 122 | |
| 35 | (16, 17) | 125 | 133 | |
| 36 | (16, 18) | 131 | 134 | |
| 38 | (18, 18) | 144 | 146 | |
| 40 | (20, 18) | 157 | 160 | |
| 42 | (20, 20) | 170 | 175 | |

At orders 23 and 24 the joins give 61 and 66, against methods with 60 and 65.

**Caveats.**
- These are counts for the caterpillar (linear) conditions only, modulo P.
- They need the two parts in characteristic 0 with real nodes. Only k <= 10 is lifted; [corrected, check B] every join
  in the table uses at least one part with k >= 11, which is not lifted, so none of the joined counts is established
  over R.
- The first part needs z = 1 or every z_s != 0, which holds modulo P here.
- They are not methods for all trees, so the comparison in the last column is between different problems.

## 6. Files

All scripts are in this folder. The workstation copy runs in its own directory: a copy of `../game_search` plus these
files, and the venv of `../game_search`.

**Scripts.**
- `play.py`: plays of the finish ends (Section 1), with options:
  - PLAY_SIG: generic-rank signatures;
  - PLAY_LOCUS: rank-drop loci before a stage;
  - PLAY_DIV: roots of a one-dimensional U_j.
  Output: `res/play<p>.json` and `logs/play<p>.log`, p = 20..32.
- `search2.py`: `../game_search/search.py` plus GS_TARGET (prune to a given d-profile).
- `env2.py`: special nodes of the constraint matrix including the rows U_(Lc-1) (`special_nodes2`).
- `tplay.py`, `tsolve.py`, `la.py`: template replay of a record play in the modular game, and the one-parameter
  lookahead (rational reconstruction of the obstruction modulo P). These are diagnostic only (Section 2). `tsolve.py`
  stops at stage 14, and later crashes by recursion depth (`logs/ts8_20.log`).
- `transfer.py`, `warm.py`, `lift.py`, `qe.py`: Sections 3 and 4.
- `scale.py`: t -> alpha t (Section 5).
- Drivers: `launch2.sh` (pinned, memory-capped, PID recorded), `run_plays.sh`, `seeds10.sh`, `joins2.sh`.

**Results.** [corrected, check A] In this repository the modular results are in `res/`; in the workstation directory
the same files, and the lift files, are in `res2/`.
- `res/w*.json`, `res/wm*.json` (workstation: `res2/`): modular systems (A, eta, nodes, functionals, move log).
- `res2/lift*.json` (workstation only): exact data over K or L; an entry is a polynomial in x = T, or a pair (u, v) for
  u + v s. The stored `lift8.json` and `lift9.json` lack the key `extension_D` (written by an older `lift.py`);
  regenerated files have the same data (check A).

**Commands** (in the workstation directory):
- `python warm.py op20.json 8 20 1 1.0 1,2,3 -1 2 1 1 out.json` (0.5 s);
- `GS_MACRO=2,3,4,5 python warm.py op20.json 14 120 3 1.0 1,2,3 -1 2 1 1 out.json` (8 min);
- `python lift.py op20.json res2/w8.json 1 20 out.json` (4 s) [corrected, check A: `res/` before];
- `python join_b.py first_scaled.json second_scaled.json`.

op20.json is written by `../checks/orders20_23_exact/dump.py` (see run.sh there). It is not copied here (526 kB).
The exact lifted systems (`lift.py` output, 0.9, 2.7 and 17 MB for k = 8, 9, 10) are not copied either. They stay on
the workstation and can be regenerated in 4 s, 15 s and 3 min: the random choices are seeded.
`diag_dfs.py` and `diag_lookahead.py` are the diagnostics of Section 2.

The k = 29 run has finished: `logs/wm29.log`, `res/wm29.json` (152 stages; Section 0) [added; not covered by checks A
and B, verified by the supervisor with check B's verify_c.py — see commit].

## 7. Open points

- Lift the macro-move systems: add the layer move to `env_q.py`, and towers of extensions to `qe.py`.
- A two-parameter lookahead (Section 2) would let the search find openings like this one by itself, and perhaps other
  openings for which no design exists. The other openings of E20, Section 3 (I beta F4, II alpha F4 with the other
  roots, and F2) could be transferred the same way.
- Wider beams help, but not always (k = 14: 49 at B = 20 and 60, 48 at B = 120; k = 13: 43 at B = 20 and 60, 44 at B = 120 with another seed). So the counts at k >= 11 are not settled.
