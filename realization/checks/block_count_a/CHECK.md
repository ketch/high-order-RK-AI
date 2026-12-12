# Check A of `realization/block_count/NOTES.md` (Lemma D, the hand bound, the constant 1/3 for distinct nodes)

Date: 2026-12-12. Independent checker A (one AI agent). Focus: the proofs, line by line. The author's folder was not
edited. Checker B works independently; no coordination.

Labels: [P] proved (argument checked or written out here); [X] exact integer computation; [M] exact computation modulo
the prime P = 2147483579; [N] numerical fit; [H] heuristic; [Q] quoted (place given).
[BC] = `../../block_count/NOTES.md` (the note checked); [S2] = `../../superlinear/step_two/NOTES.md`;
[SL] = `../../superlinear/PROOF.md`; [GR] = `../../growth/PROOF.md`; [CD] = `../../constants_diag/NOTES.md`;
[SP] = `writeup/proof/short_proofs.tex`.

## Verdicts

| claim of [BC] | verdict |
|---|---|
| Lemma D: q <= kappa + e + sum_c floor(m_c/2) in an exact block | **holds [P]**; every step checked; corrections 1-3 are wording |
| Remark 3 (finish end: D = Pi(I - C)Pi after a change of basis; multiplicities = node multiplicities) | **holds [P]** (correction 4: the label lem:hsix no longer exists) |
| budR (R = pi, per level) is implied by Lemma D in the count | **holds [P]** (code read; X is constant inside an exact block) |
| 3.2(a) hand bound N(g,h) <= g^2 + gh + 3g + 2h + 1 for distinct nodes | **holds [P]**; equal to the maximum of the model the argument uses, at every g + h <= 24 [X] |
| 3.2(b) grouping over up/down steps | **holds [P]**; written out below with explicit constants (Section 4) |
| **S(p) >= p^(3/2)/3 - O(p) for explicit methods with pairwise distinct nodes** | **proved [P]**, with correction 5 (reduction within the class must be stated); explicit form: S_dist(2q) >= q + 1 + L(q) + L(q-1), L in Section 4, i.e. p^(3/2)/3 - 1.12 p - O(p^(1/2)) |
| constant stays 1/3 if pi = o(p) | **holds [P]**; the loss is O(p + pi p^(1/2)) (correction 7) |
| Section 4: a chain pair gives rank 1 to S at every level where both stages are new in one exact block | the rank statement **holds [P]**; "counting pairs alone does not move the general constant" is a heuristic reading and should be labeled [H] (correction 8) |
| Data claims of Section 1.2 (62 files, 1,829 blocks, one excess block, largest q per kappa) | **reproduced [M]** with independent code that computes the operators themselves |
| 3.1 table for distinct nodes (388 at order 100, ...) | arithmetic not rechecked here (checker B's part); its validity for distinct-node methods needs correction 6 |

## 1. Lemma D, line by line

**Hypotheses as used.** Level k; rows V_j on the relevant stages orthogonal to F_j; Z_s, W_s, kappa_s = dim Z_s - dim W_s,
S, T: W_s -> Z_s as in [S2] Section 1. [BC]'s exact block (maximal run without alpha, beta, down stage) is [S2]'s exact
block: alpha = order exactly k = last stage of V_k that is not one of V_(k+1) = [S2]'s free stage; beta = order exactly
k+1 = [S2]'s b-stage. [BC]'s kappa = dim U_(k+1) - x - 1 equals kappa_s by (2) of [S2]. q = dim Q = number of new stages
in (a, b] (Z grows by one exactly at new stages). e: [S2] Lemma 1 uses e = dim ker(S on W_b) <= 1, and e = 0 when
X(b) = 0; [BC] uses e = 0 if X(b) = 0 and e <= 1 otherwise, which is the same bound. All consistent.

**Step (i) [P].** In any block (no free, no down stage) V_k(s) = V_k(a) + V_(k+1)(s) for a <= s <= b, so
Z_s = Z_a + trunc(W_s) and iota(W_s/W_a) = Q_s := Z_s/Z_a. For w in V_(k+1)(s), wD is in V_k(s) ((F4) and same support),
so tau(Q_s) is in Q_s. If s is new, s is a last stage of V_k and is not free, hence a last stage of V_(k+1)
(correction 1: say this; it is why a w in V_(k+1)(s) with w_s = 1 exists). Then V_k(s) = V_k(s-1) + span(w), Q_s/Q_(s-1)
is spanned by the class of trunc nu(w), and T nu(w) = nu(wD) = c_s trunc nu(w) + nu(w(D - c_s)) with w(D - c_s) in
V_k(s-1). So tau acts on Q_s/Q_(s-1) by c_s, the D-entry of stage s. Q_s = Q_(s-1) at stages that are not new. Hence
tau is triangular on the flag with the D-entries of the new stages on the diagonal, and dim G_c = m_c. Correct.

**Step (ii) [P].** tau is diagonalizable: Q is a quotient of V_k(b)/V_k(a), which embeds D-equivariantly in the space of
rows on (a, b] (modulo rows on stages <= a), where D acts diagonally; every class has a representative in V_(k+1)(b) and
w -> wD is the restriction of that diagonal action; restriction to an invariant subspace and passage to the quotient
(the kernel is D-invariant because iota is an isomorphism and T(W_a) is in Z_a) keep diagonalizability. This is [S2]'s
sentence, which is terse but correct. The relation: for w in V_(k+2)(b), nu_j(wDA) = (j+2)nu_(j+2)(w),
nu_j(wAD) = (j+1)nu_(j+2)(w), nu_j(wA^2) = nu_(j+2)(w) for j <= k, and V_(k+1)(b) = V_(k+1)(a) + V_(k+2)(b) in an exact
block, so sigma tau - tau sigma = sigma^2 on Q (rows act on the right; [BC] writes "tau S - S tau"; the sign does not
matter since the Lemma of [SL] applies to C and to -C; correction 2). sigma is nilpotent (A strictly lower
triangular). The Lemma of [SL] [Q, checked] gives sigma^2 = 0; then sigma commutes with tau, preserves each eigenspace
G_c, and sigma^2 = 0 on G_c gives rank(sigma|G_c) <= floor(m_c/2). Since Q is the direct sum of the G_c and sigma
preserves each, rank sigma = sum_c rank(sigma|G_c). Correct.

**Step (iii) [P].** ker sigma = {x in W_b : Sx in Z_a}/W_a, of dimension
dim ker(S|W_b) + dim(S(W_b) cap Z_a) - dim W_a <= e + dim Z_a - dim W_a = kappa + e. This is the first paragraph of the
proof of [S2] Lemma 1 [Q, checked in `../step_two/CHECK.md`]. q = dim ker sigma + rank sigma gives Lemma D. Correct.

**Lemma D is proved [P].** It is a short and clean strengthening of L1 (which is the case "sigma^2 = 0 only").
Correction 3 (wording): "m_c = number of new stages of the block with node c" should say "with D-entry c"; at the
finish end the D-entries are 1 - (node), which has the same multiplicities (Remark 3, below).

**Remark 3 [P].** The change of basis is now situation (ii) of the subsection "Columns and rows together" in Section
"A stronger bound from order 12 on" of [SP] (the label `lem:hsix` cited in [GR] and [BC] does not exist in the current
[SP]; correction 4). There T = identity with column j replaced by the end column x; Cx = x forces x to be supported on
stages with node 1, so T commutes with C and T^(-1) C T = C: the diagonal is unchanged, not only its spectrum. Then
stage j (node 1, column j of A zero) is moved to the end, keeping the other stages in order (a permutation of the
diagonal), and the transposition and reversal give D = Pi(I - C)Pi (a permutation of 1 - c_i). Type III uses no change
of basis; the reflection (h = 0) is the same map. So the multiset of D-entries on the relevant stages is contained in
{1 - c_i}, and the equal-value multiplicities are at most those of the nodes. The moved stage becomes the excluded
stage o. Confirmed.

## 2. The budR rule in the count [P]

`../../block_count/count_big.cpp`, lines 78-87 (read): `run` counts the new rho stages since the last alpha (A+, A0),
beta (B+, B0, down beta) or down stage, so it is q of the current exact block; a rho without effect is not an event and
does not reset it, as it should not. The budget unit is charged when `run > kap + X`. Since X(s) changes from 0 to
nonzero only at an old free stage or a down stage ([S2] 3(c)), X is constant in an exact block, so the charged amount
is max(0, q - kappa - [X != 0]) <= max(0, q - kappa - e) <= pairs of the block (Lemma D). Summed over the disjoint
blocks of one level, sum_B floor(m_(c,B)/2) <= floor(M_c/2), so the total is <= pi. bud0 is blkhalf of [CD] (same caps,
L1 kept but implied). The rule is implied by Lemma D, given that the count's other rules hold (correction 6).

## 3. The hand bound 3.2(a) [P]

The argument is correct as written: kappa = (#new alphas so far) - (#down stages so far); all new stages lie before
U_k = 0, where kappa >= 0, so at most g down stages matter; separators (alphas, betas, down stages; a down beta counted
once) give at most 2g + h + 1 exact blocks; the kappa bounds i (after the i-th alpha), g - j (after the j-th down stage),
g (after a beta), 0 (first block) sum to at most g^2 + gh; e <= 1 per block; plus <= g + h new alphas and betas.
Every new stage at level k is an alpha, a beta, or a new rho, and the new rhos lie in exact blocks.

[X] `handbound.py` part (a): a DP over all event sequences of exactly this model (e = 1 in every block) equals
B(g,h) = g^2 + gh + 3g + 2h + 1 at every pair g + h <= 24 (`logs/handbound_equal.log`), so the arithmetic of the hand
argument is exact for its own model and the bound has no slack to find there; with e = [X != 0] the
maximum is lower (152 against 169 at (8,8)). `cmp_bud0.py`: the author's bud0 table (`res/bud0_S80_K2500.json`) is
<= B(g,h) at all 3,003 pairs g + h <= 80, <= this relaxed DP at g + h <= 22, and equals g^2 + gh + h - 1 at the pairs
printed (`logs/cmp_bud0.log`).

## 4. The grouping 3.2(b), written out [P]

Fix pi >= 0 (pi = 0 for distinct nodes). By Lemma D and Section 3, at every level k with 1 <= k and 2(k+1) <= p (columns;
2(k+1) <= p - 1 for rows), with g = g_k, h = g_(k+1), B(g,h) = g^2 + gh + 3g + 2h + 1:

  k - pi <= B(g_k, g_(k+1)).   (*)

Call k *down* if g_k >= g_(k+1), *up* otherwise. Put m = k - pi >= 1.
- Down: m <= 2g^2 + 5g + 1 < 2(g + 5/4)^2, so g_k > sqrt(m/2) - 5/4.
- Up: g <= (s - 1)/2 with s = g + h, so B = gs + 2s + g + 1 <= s^2/2 + 5s/2 + 1 < (s + 5/2)^2/2, hence
  g_k + g_(k+1) > sqrt(2m) - 5/2.
(Both checked at the worst k = B(g,h) for all 0 <= g, h <= 400, `handbound.py` part (b) [X].)

Partition the indices k0 = pi + 1, ..., K - 1 into groups: each maximal run of up indices a, ..., b - 1 together with the
following index b (which is down), and every remaining down index alone. Write f(k) = sqrt((k - pi)/2).
- Down index alone: g_k > f(k) - 1.25.
- Run a, ..., b: (pair) g_a + g_(a+1) > sqrt(2(a - pi)) - 2.5 = 2 f(a) - 2.5 >= f(a) + f(a+1) - 2.5 - 0.30 (since
  f(a+1) - f(a) <= 1 - sqrt(1/2) < 0.30 for a - pi >= 1); (singles) for a + 2 <= j <= b, j - 1 is up, so
  g_j > g_(j-1) and g_j >= (g_(j-1) + g_j)/2 > f(j-1) - 1.25 >= f(j) - 1.55.
- End: if the last run reaches K - 1 it is cut there; the pair and the singles still apply, except when the run is the
  single index K - 1, where only g_(K-1) >= 0 is used: a shortfall of f(K - 1) - 1.62 < sqrt(K/2) against the
  per-index target f(k) - 1.62.
So every index loses less than 1.62, and

  d_K >= L_pi(K) := sum_{k=pi+1}^{K-1} sqrt((k - pi)/2) - 1.62 max(K - pi - 1, 0) - sqrt(K/2).

With pi = 0 and the integral bound, L_0(K) >= (sqrt 2/3)(K - 1)^(3/2) - 1.62 K - sqrt(K/2).
[X] `handbound.py` part (c): the exact minimum of sum g_k under (*) alone (a DP over integer sequences, K <= 2500) is
>= L_pi(K) for every K <= 2500 and pi = 0, 3, 10, 50, and its fit over K in [625, 2500] has a = 0.4715 (pi = 0) against
sqrt(2)/3 = 0.4714 [N]. So the constant of the grouping is exactly what (*) allows: nothing is lost and nothing more can
be obtained from (*) alone.

**Stage bound.** For p = 2q the cut of Corollary 2 of [SL] gives n >= q + 1 + d_q + dh_(q-1) ([BC] writes q instead of
q + 1; harmless), with d_q >= L(q) at the start end and dh_(q-1) >= L(q-1) at the finish end (the levels used are
k <= q - 1 for columns and k <= q - 2 for rows, inside the ranges above). Hence
S_dist(p) >= p^(3/2)/3 - 1.12 p - O(p^(1/2)); for odd p the same with n >= q + 1 + d_q + dh_q. [P]

**With pi pairs.** sum_{k<=K} (sqrt(k) - sqrt(k - pi)) = O(pi^(3/2) + pi K^(1/2)), so the bound is
p^(3/2)/3 - O(p + pi p^(1/2)), and the constant is 1/3 iff the loss is o(p^(3/2)), i.e. for pi = o(p). [P]

## 5. Inputs, and the class of methods (correction 5)

The argument of [BC] is run on "a generalized tableau with the fewest stages among all generalized tableaux of order p"
([SP], Section 2). A distinct-node method need not be one, and the global minimum may have equal nodes. What is needed:
the reduction in the proof of `lem:min` ([SP]) replaces C by its restriction to an invariant subspace (columns) or by its
action on an invariant row space, diagonalized; every eigenvalue of the restriction has multiplicity at most its
multiplicity in C. So, starting from a distinct-node explicit method with s stages and reducing (columns, then rows,
repeating while n drops), one gets a generalized tableau of order p with n <= s stages, the two spanning properties of
`lem:min`, and pairwise distinct nodes (more generally, pi does not increase). Every fact used in Sections 1-4 uses
minimality only through these spanning properties: (F1) through both spanning properties (rows in type I, columns of the original tableau in types II, III), `lem:end` (b) through "bW spans the rows", (F2) through
"the columns w(A,D)z span" ([SP] fact (b) in "Columns and rows together"), the type II change of basis keeps n and C,
the reflection keeps the class; `lem:sep`, (F4), [S2] Section 1 and Lemma 1, N >= min(k, p - k), Lemma D and the cut use
only the order conditions. With this sentence added, the theorem for distinct-node methods is proved. I did **not**
check whether all rules of the full count (`count13` rules of [G13], the "stored" caps, the special rules and floors of
`bounds_big.py`) also use minimality only through the spanning properties; until that is checked, the 3.1 table rows
are valid for the global minimum (general methods with at most pi pairs, if that minimum has at most pi pairs, which is
not the same statement) but not yet established for the class of distinct-node methods (correction 6). The asymptotic
statement of 3.2 does not depend on this.

## 6. Section 4 of [BC] (chain pairs)

[P] If stages s1 < s2 share a node and, as rows of V_(k+1), satisfy nu(w_2 A) = nu(w_1) modulo Z_a (the functionals
psi o J and psi), and both are new in one exact block (a, b], then sigma[w_2] = [w_1] != 0 in Q, so rank sigma >= 1 at
that level. This needs only the definitions. In the data, every one of the 19 blocks with an equal-node pair has
rank sigma = number of pairs exactly (`logs/lemD_ops_all.log`), consistent with this. The conclusion "counting pairs
alone does not move the general constant" is a statement about a proof strategy, supported by the counts p^2/16 needed
versus (pairs) x (levels per pair), where "intervals of length about sqrt p" is an average (about p^2/8 incidences
(stage, level at which it is new) per end over about c p^(3/2) stages), not a bound. It should carry [H] (correction 8).
What is proved is narrower and should be said: budR uses a per-level budget pi; Lemma D gives no per-pair bound on the
number of levels at which one pair produces excess.

## 7. Computations

`lemD_ops.py` (own code, from (A, C, eta) mod P and the definitions of [S2] Section 1: F_j, rows V_j with w_0 = 0
orthogonal to F_j in last-stage echelon form, nu_j(w) = w C^j eta / j!, Z_s, W_s, free/b/down/new stages; no import
from the author's folder). For every exact block with q >= 1 it builds sigma and tau on Q = Z_b/Z_a in the basis
x_i = nu(w_(s_i)) and checks, failing fast: images of W_a in Z_a and of W_b in Z_b; tau upper triangular with the nodes
on the diagonal; sigma tau = tau sigma; sigma^2 = 0; eigenspace of tau at c has dimension m_c (diagonalizable);
rank(sigma|G_c) <= floor(m_c/2); rank sigma = sum of these; dim ker sigma <= kappa + e; e = 1 only if X(b) != 0;
kappa constant in the block; q <= kappa + 1; Lemma D. Also number of new stages = k at each level.

Results [M] (`logs/lemD_ops_all.log`, 82 s on the laptop, one core): the 62 files of [BC] Section 1.2 (all
`../../constants_diag/res2/*.json`; q4-q6, qr4-qr9, r*, s*, mac*, w11-w14, seed12, seed20 of `../../game_search/res/`):
**1,829 exact blocks with q >= 1, all steps hold in all of them**; 19 blocks contain an equal-node pair, all with
rank sigma = pairs > 0; one block has q > kappa + e: wm38, level 35, kappa = 8, e = 0, q = 9, 3 pairs, rank sigma = 3,
dim ker sigma = 6. Largest q per kappa: 1, 2, 2, 3, 4, 6, 7, 9, 7, 2, 3 for kappa = 1..11, identical to [BC] Section
1.2; no block with q >= 2 kappa - 1 at kappa >= 2. So the data statements of [BC] 1.2 are reproduced.
Negative control (`logs/lemD_ops_control.log`): with T replaced by the plain shift (a wrong action of D) the diagonal
check fails at the first block with a new stage (s12, level 4).

`handbound.py` (Sections 3, 4; 2 s): `logs/handbound.log`. `cmp_bud0.py`, `cmp_budR.py`: comparisons with the author's
tables (`logs/cmp_bud0.log`, `logs/cmp_budR.log`): N_R = min(N_stored, N_0 + R) at all 703 pairs g + h <= 40 for
R = 5, 20 (699 and 682 pairs with N_R = N_0 + R), as stated in [BC] 3.1. These two are comparisons of the author's
own tables, not an independent count.

Reproduce (from this folder):

    python3 -B lemD_ops.py ../../constants_diag/res2/*.json ../../game_search/res/{q4,q5,q6}.json ../../game_search/res/qr[4-9].json ../../game_search/res/r*_B20.json ../../game_search/res/s*_B20.json ../../game_search/res/mac*.json ../../game_search/res/w1*_B60.json ../../game_search/res/seed12.json ../../game_search/res/seed20.json
    python3 -B lemD_ops.py --control ../../game_search/res/s12_B20.json      (must fail at the diagonal check)
    python3 -B handbound.py 24 2500
    python3 -B cmp_bud0.py ../../block_count/res/bud0_S80_K2500.json
    python3 -B cmp_budR.py 5 ../../block_count/res ; python3 -B cmp_budR.py 20 ../../block_count/res

No workstation job was run.

## 8. Numbered corrections

1. Lemma D, step (i): state that a new stage of an exact block is a last stage of V_(k+1) (new => last stage of V_k;
   not free => last stage of V_(k+1)); this is what provides w in V_(k+1)(s) with w_s = 1.
2. Step (ii): with rows acting on the right the relation on Q is sigma tau - tau sigma = sigma^2; the Lemma of [SL]
   applies with C = -tau (or the sign is irrelevant); say so, or write the relation in this order.
3. Lemma D: "node c" should be "D-entry c" (at the finish end the D-entries are 1 - nodes; same multiplicities).
4. Remark 3 and [GR] cite `lem:hsix`, which is not a label of the current [SP]; the change of basis is in situation (ii)
   of "Columns and rows together" (Section "A stronger bound from order 12 on"). Remark 3 itself is confirmed: T commutes
   with C, so the diagonal is unchanged up to the permutation and the map c -> 1 - c.
5. 3.2 and Summary 3: add that the bound is for the least n over generalized tableaux with pairwise distinct nodes
   (resp. at most pi pairs), and that the reduction of `lem:min` stays in this class and gives the spanning properties,
   which are all that the argument uses (Section 5). Notation: write S_dist(p) rather than S(p), since S(p) is the
   general minimum in [CD].
6. Section 3.1 (table for distinct nodes / pi pairs) is conditional also on every rule of the full count holding for
   the class-minimal tableau (minimality used only through the spanning properties); not checked here. Label it so.
7. 3.2(b): the cut is n >= q + 1 + d_q + dh_(q-1) (not "+ q"); "with k replaced by k - pi" gives
   S >= p^(3/2)/3 - O(p + pi p^(1/2)); state this form. The grouping and constants are now written out (Section 4); the
   label of Summary 3 can become [P] once corrections 5 and 7 are applied.
8. Section 4, second bullet: keep [P] for the rank-1 statement; label "counting pairs alone does not move the general
   constant" and the "intervals of length about sqrt p" estimate [H].

## 9. Not checked

The adversarial runs of [BC] 1.3 and the workstation budget runs; the arithmetic of the 3.1 table (S_lb values, fits);
Remark 2's reading of the [IP] examples ((lam, r) pairs depend on the stage order, as check B of [IP] noted); the
validity of the full count's rules for class-minimal tableaux (correction 6).
