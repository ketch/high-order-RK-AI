# Check A of `h1_next/NOTES.md` and `h1_t1/NOTES.md`

Date: 2026-12-11. Independent checker A (one AI agent). I did not coordinate with the other checker. I did not edit
`../../h1_next/` or `../../h1_t1/`.

Labels: [P] proved (checked line by line by hand here); [X] exact computation over Q or Q-bar with my own code;
[M] modulo a prime; [Q] quoted; [H] hypothesis. [HN] = `h1_next/NOTES.md`, [HT] = `h1_t1/NOTES.md`,
[IP] = `h1_lemmaIprime/NOTES.md` (checked twice, FINDINGS 205; its Lemmas 3, 4, 5, 9, Theorem 10, (F0) are used here as
[Q] and were not rechecked).

## Verdicts

| note | verdict |
|---|---|
| `h1_next/NOTES.md` | **holds with corrections** |
| `h1_t1/NOTES.md` | **holds with corrections** |

In short:
- All statements labeled [P] in both notes are correct as proved (Proposition 1, Lemmas A, B, C of [HN];
  Proposition R, the consequences in Section 2, normal form X1, Lemma E, Proposition X1, Lemma K and its Corollary of
  [HT]). There is one small gap in a side remark (Lemma B, x' = 1; correction HN-5 below).
- **[HT]'s counterexample to the local T1(3) is correct** [X, my own code]. A first block of four new stages followed
  by a down stage with W(4) != 0 exists for x' = 2 (`ex/cc_2_8`, `ex/cc0_2_9`) and for x' = 1 (`ex/x1_2_7_3`,
  `x1_2_8_3`, `x1_3_8_-1`). None of these spaces is killable: my exact closure over Q-bar stops at 5 < x + 3. So **T1(3)
  as stated in [HN] is false**, and [HN] Status 5, Section 5 and Section 6 have to be corrected (Section 4 below).
- [HN]'s exact example (Section 3.3) is correct, and so is its claim "every kill has n = 2". The note proves only
  n <= 2; I checked n >= 2 exactly.
- **[HT]'s explanation of why [HN]'s data missed the configuration is wrong for the chain-family blocks** (correction
  HT-1). In my exact replay, every one of the 156 random first blocks of 4 in the 13 relevant chain spaces has
  D Q_1(U) inside W. The actual obstruction in those spaces is dim S_2 = 4 < 5 [X]. The conclusion "the 138 blocks
  are not evidence for T1(3)" still stands.
- The data counts of [HN] Sections 3.1 and 3.2, and the conditional gains table of [HN] Section 5, are reproduced
  exactly (Section 2.6, 2.7).

## 1. My own code (written for this check)

| file | purpose |
|---|---|
| `mycl.py` | Exact closure over Q-bar with all nodes. Generic part: a basis of ker M(c) computed symbolically over Q(c) (sympy `DomainMatrix`), then the coefficient vectors of each power of c. Special nodes: gcd of three random compressed determinants det(P M(c) Q), factored over Q; irreducible factors of degree > 1 handled in Q[c]/F. It differs from check B's `xclos.py`, which samples rational points for the generic part. |
| `blocks.py` | Exact verification of "first block of new stages + down stage": candidate spaces at each node, a random choice, R-injectivity, existence of a down stage (dim(Cand cap (M_n + K)) > dim(Cand cap M_n)), and W(n) = U |
| `lemAB_struct.py` | Exact test of every structure statement of [HN] Lemmas A, B and [HT] Sections 1-2 on the counterexamples |
| `sparse_n.py`, `pm_block.py`, `sharp_ctrl.py`, `cc_formula.py` | [HN] 3.3 (n >= 2), [HN] 3.2 (b = 3 local example, sharp control), [HT] Summary 1 formulas |
| `wstar.py`, `wss.py`, `rblocks.py`, `diag_blocks.py`, `s2_chain.py` | Test of [HT] Section 5 (why [HN]'s data missed the configuration) |
| `tally_logs.py`, `gains_mine.py` | My own tally of [HN]'s logs; my own driver for the conditional gains (functions of `growth14/gains.py`) |
| `alg_test.py` | Positive test of `mycl.py`'s algebraic-node path (nodes +-sqrt 2) against `xclos.py` |

**Controls for `mycl.py`** (`logs/closure_examples.log`, `logs/alg_test.log`) [X]. Known killable spaces give a full
closure: `ctrl3` (2, 3, 4), `sharp6` (3, 5, 7) and `sharp12` (4, 7, 10), as in [IP] Section 2. Known non-killable spaces
give exC (3, 4) and exB (3, 4), also as in [IP]. Spaces with nodes +-sqrt 2 (k = 6, 7) agree with `xclos.py`
(levels 3, 5 and 3). The negative control of `blocks.py`: `ex/neg_cc.json` fails (`logs/blocks_examples.log`).

## 2. `h1_next/NOTES.md`

### 2.1 Proposition 1 (Claim D implies H1) [P, holds]

The induction is correct. b = 1 is not killable ([IP], check A, Correction 2). If n = x, Theorem 10 gives the bound.
Otherwise U = W(n) != 0, and (U, Q_1(U)) is killed in the closure model by the restriction step ([IP] proof of Lemma 7,
then Step 0). Its gap satisfies b'' <= b - 1, because Q_1(U) lies in W1(n+1), which has dimension x + b - n - 1, and
b'' >= 2 because gap 1 is never killable. Induction gives x' <= 2b'' - 2, Claim D gives n <= 2(b - b''), and the sum
is x <= 2b - 2. Checker item 2: the induction does use Claim D for restricted closure-model kills, and the hypothesis
("every killable space, closure model, every gap") covers them.

### 2.2 Lemma A [P, holds]

(i) Zf = ag + gamma g - cg lies in M_n cap K = 0, so Z = 0 on P = M_(n+1), and [IP] Lemma 4 applies.
dim(P cap K) = 1, because R(P) = R(M_n) has dimension n. The g-components (a + xi - c) g_xi = 0 give g = g_c with
ag = 0, so g is in L_c.

(ii) The eigencomponent argument is correct. (gamma - (d+1)a)e lies in P cap K = <e>, which forces e = e_mu and ae = 0.
But Se = R e_d/(d+1) != 0.

(iii) Q_1(U) lies in W1(n+1). This uses f_(n+1)(U) = 0, which holds because f_(n+1) is down. Equal dimensions when
b'' = b - 1 give P = Q^perp. The degree argument via (ii) is correct. The Remark (dim(P' cap K) = b - b'') is correct.

**Observation (used by [HT])**: Section 4 says "Throughout: W killable", but the proofs of Lemmas A and B use only the
stage functionals f_1, ..., f_(n+1) (with (K1)-(K3) on their span) and [IP] Lemmas 4, 5, 9 and (F0). None of these
needs a kill. Lemma C needs only one further stage. So Lemmas A and B hold for any partial stage sequence. [HT] applies
them to non-killable spaces, which is legitimate. [HN] should state this.

### 2.3 Lemma B [P, holds; one gap in a side remark]

- ker(a|P) = P cap Lambda.
- dim ker >= 3, from a^2 = 0 and dim P = 5.
- Hence Lambda is contained in P, rank(a|P) = 2, Q lies in JW, and DQ lies in W.

All correct.

Subcase (I) is correct line by line: H_J, Lemma 9, f_0 in P_0, Lambda = a(P) (+) <f_0>, ord U = o + 1,
R(a(P)) = ann(DQ), W cap JW = (DQ)_(>o), and the inclusions of tD^2 U and D^2(U_(>= o+2)) in W.

Subcase (II) is correct: kappa spans (W + JW)^perp, and Lambda = a(P) (+) <kappa> with a(P) = a(M_4) = M_4 cap Lambda.

**Gap (correction HN-5).** For x' = 1 the claim "W = <u, u', tu', tu''> + (one more element)" needs tu'' not in
<u, u', tu'>, which is not shown. A relation tu'' = al u + be u' + ga tu' is a Laguerre-type equation, and polynomial
solutions are not excluded by the argument. What is proved is "W contains u, u', tu', tu''" and
W cap JW = <u, tu'>. In all examples of [HT] the four are independent (`ex/x1_*.json`).

**Lemma B is now tested** [X] (`logs/struct.log`). [HN] says its hypotheses never occurred in the data. In the five
[HT] examples (cc_2_8, cc0_2_9, x1_2_7_3, x1_2_8_3, x1_3_8_-1) every statement of Lemma A (iii) and of Lemma B,
subcase (I), holds exactly. All five are in subcase (I); subcase (II) is not exercised.

### 2.4 Lemma C [P, holds]

The case theta = 0 is correct: g' lies in L_(c') cap P and not in a(P), so Lambda = a(P) (+) <g'>. Both node cases then
contradict Lemma 9. The case c' = c is correct as well. Write kappa = f_(n+1) - m with m in M_n. Then
kappa_c = f_(n+1) - m_c, and a g'_c = theta kappa_c would put f_(n+1) in M_n. The status line "history outside
every L_c" is correct: g' in L_c with c != c' would force R g' = 0. Lemma C is not exercised by any example.

### 2.5 Section 3.3: the exact example [X, P; holds]

`ex/ex_b3x3_sparse.json`, own closure (`logs/closure_examples.log`):
- levels 2, 3, 5, 6 = x + b, so the space is killable;
- the level-1 special polynomial is c^2 (c - 3/61), so the special nodes are 0 and 3/61;
- dim S_2 = 3, with rank 2 on W.

By [IP] Lemmas 4, 5, every first block lies in S_2, so n <= 2 [P].

[HN] Status 3 says "every kill has n = 2", which also needs n >= 2. I checked it [X + P] (`sparse_n.py`,
`logs/sparse_n.log`):
- f_1 must lie in L_0 or L_(3/61), each of dimension 1;
- the history of f_2 is 0, or a multiple of f_1, which forces node c' = c(f_1);
- at every possible node, the candidates for f_2 that are down lie in <f_1>.

So f_2 is always new, and n = 2 in every kill. [HN] should add this step.

### 2.6 Section 3.2: "Claim D is not local" [X for b = 3; M for b = 4, 5; holds]

`pm_block.py` (`logs/pm_block.log`), exact [X]:
- the rows of `ex/ex_b3x4_pm.json` satisfy w(1) = 0 and (J^2 w)(1) = 0, have degree <= 6 and rank 4;
- the nodes (0, 1, 1), (1, 0, 1) and (1, 1, 0) give a first block of 3 new stages followed by a down stage at node 1;
- U = W(3) has dimension 1 and b'' = 2, and U is killable (levels 2, 3);
- W itself is not killable (levels 3, 4, closure 4 of 7; [HN] reports the same from check B's `xclos.py`).

So n = 3 > 2(b - b'') = 2 in a configuration that does not extend to a kill. My tally of [HN]'s logs
(`tally_logs.py`, `logs/tally_logs.log`) reproduces the table of `summary_partial.txt` and the statements of 3.2:
- the largest n followed by a down stage is 3, 5, 6, 4, 4, 3 for b = 3..8;
- no record has n >= 2b - 2;
- blocks of length 4 occur 138 times and blocks of length 5 occur 12 times (b = 3, x >= 5);
- the 70 T2 instances (3, 5, 3, 2, 2, not killable) are reproduced.

Correction HN-2 (wording). Status 2 says "for b = 3 (n = 3, b'' = 2) and, for b = 4 and 5, even when W(n) is
killable in the restricted model". The b = 3 example also has W(n) killable in the restricted model (its log key is
"(3, 4, 3, 1, 2, killable)"). The b = 4, 5 instances are [M], and the killability of their W is not logged.

The sharp control is confirmed exactly (`sharp_ctrl.py`): in `sharp6`, 30 node sequences from {0, 3, 7} give a block
of 4 followed by a down stage (W(4) = 0).

### 2.7 Section 3.1 data [M, reproduced from the logs]

My tally gives the following, as stated in the note:
- 2,123 spaces (b = 3..7: 621, 1084, 294, 111, 13);
- 16,984 sequences, 6,551 with an early down stage, 1,740 of them with b'' = b - 1;
- n <= 2 in those 1,740, and Claim D is never violated;
- lam <= b - b'' fails in 176 sequences;
- dim(P cap K) = b - b'' always, and f_(n+1) always lies in P;
- no killable space has x > 2b - 2.

Lemma A (iii) data: deg U = deg W in 134 of 134 sequences with b'' = b - 1, and it fails in 5 of 274 sequences
otherwise. This tally is of their logs ([M], modulo 41); I did not rerun `downs.py`.

### 2.8 Section 5: T1(3), T2, and the conditional gains

- The reduction is correct [P]. For b = 3, x = n + x' with n <= 4 and x' <= 2 (Theorem 6 on the gap-2 state). The
  forms with x >= 5 are (4, 1), (3, 2) and (4, 2). T1(3) for x' in {1, 2} and T2 exclude all three, and T1(3) for
  x' = 2 alone gives x <= 5.
- **T1(3) as stated (local) is false** [X]: see Section 3.1 below. Only the form "in a kill" (T1k(3) of [HT]) can be
  used, and it is open [H].
- The gains table is reproduced with my own driver (`gains_mine.py`, `logs/gains_5_12.log`, `logs/gains_4_12.log`)
  [X, conditional]:
  - caps (5, 12): N(3,2) = 19, N(3,3) = 26, N(4,2) = 34; 38 orders improve, total gain 69, first at order 44,
    353 at p = 100;
  - caps (4, 12): 18, 25, 33; 46 orders, total gain 146, first at order 42, 355 at p = 100;
  - the base (6, 12) gives 351 at p = 100.

  All as in the note. The first row is conditional on T1k(3) for x' = 2. The second row is conditional on T1k(3) for
  x' = 1 and 2, together with T2.

### 2.9 Corrections for `h1_next/NOTES.md`

- **HN-1 (main).** Status item 5, Section 5 and Section 6, item "T1(3)": T1(3) as stated (local: "a first block of
  length 4 is never followed by a down stage while W(4) != 0") is **false** [X, `../../h1_t1/`, confirmed by this
  check with independent code]. Replace it by
  - T1k(3) [H]: "in a kill with b = 3, a first block of 4 is never followed by a down stage while W(4) != 0";
  - for the cap x <= 5, only the case x' = 2 is needed.

  T1(b) for general b is likewise unsupported as a local statement. The supporting sentence "No counterexample in
  138 first blocks of length 4 with x >= 5 (b = 3) [M]" must be qualified: these blocks could not have shown one. For
  the 78 blocks in chain spaces this is exact: all 13 chain spaces involved have dim S_2 = 4 < 5 [X, this check], and
  a block of 4 followed by a down stage needs P = M_5 inside S_2 (Lemma A (i)). The 60 pointmix blocks were not
  tested, because their spaces are not logged. Suggested wording is in Section 4 below. The conditional gains
  table stays, relabeled: row "5, 12" is conditional on T1k(3) (x' = 2), and row "4, 12" on T1k(3) and T2.
- **HN-2.** The Status 2 wording, as in 2.6.
- **HN-3.** Status 3 / Section 3.3: "every kill has n = 2" needs the additional step n >= 2 (2.5). It is true [X].
- **HN-4.** Section 4, "Throughout: W killable": Lemmas A, B (and C, given a next stage) hold for any partial stage
  sequence. State this, since [HT] relies on it.
- **HN-5.** Lemma B, x' = 1: "W = <u, u', tu', tu''> + (one more element)" holds only if tu'' is not in
  <u, u', tu'>. Proved: W contains these four, and W cap JW = <u, tu'>. The same applies to Section 6
  ("W = <u, u', tu', tu'', w>").
- **HN-6.** Section 4, "Tests": Lemma B is now tested exactly on [HT]'s examples (2.3). Its hypotheses do occur.

## 3. `h1_t1/NOTES.md` (checker list of its Section 8)

### 3.1 The counterexamples [X, own code; holds]

`blocks.py` (`logs/blocks_examples.log`, two seeds for cc_2_8) checks each example exactly over Q:
- `cc_2_8` (nodes 0, 1, 1, 3, then 3) and `cc0_2_9` (0, 0, 1, 1, then 0): x = 6, b = 3, no monomial; four new stages,
  then a down stage (dim(Cand cap (M_4 + K)) = 2 > 1 = dim(Cand cap M_4), resp. 3 > 2); W(4) = U of dimension 2.
- `x1_2_7_3` and `x1_2_8_3` (0, 1, 1, 3, then 3) and `x1_3_8_-1` (0, 1, 1, -1, then -1): x = 5, W(4) = U of dimension 1.
- Negative control `neg_cc.json`: no new stage at node 3 at step 4. More strongly, its exact closure has
  dim S_2 = 4 < 5 (`logs/neg_cc_closure.log`), so no block of 4 followed by a down stage exists in it at any nodes
  [X + P, Lemma A (i)].
- The formulas of Summary item 1 hold exactly (`cc_formula.py`):
  - the six rows are w, g = tw' - 2w, w', g' and g'' + 42 w', in that order;
  - (t - 1) g' = 42 w + 1 * g, so delta = 1 and gamma = 42 = (d - r)(d - delta);
  - (t - 3) s2 lies in Q_1(U).

**Not killable** [X] (`logs/closure_examples.log`, own `mycl.py`). The levels are 3, 5 (closure 5 of 9) for both
x' = 2 examples, and 3, 5 (closure 5 of 8) for all three x' = 1 examples. Check B's `xclos.py` gives the same for
cc_2_8 and x1_2_7_3 (`logs/xclos_B_examples.log`). So S_2 = P (P is in S_2 by Lemma 4, and both have dimension 5),
and the closure stops there. In all five examples kappa lies in H [X] (`logs/struct.log`). Since S_2 cap K = <kappa>,
this means **(H) holds in these five** (Proposition 1 (i) of [IP]).

### 3.2 Proposition R and W cap Q = U [P, holds]

- W cap Q = U: R(Q^perp) is the annihilator of W cap Q, and it has dimension 4 = x - x'.
- (=>): A = a^T and C = gamma^T on P = V\*. (p, A iota w) = (Sp)(w) = p(Jw). M_4 = v^perp with Av = 0, because
  a(P) lies in M_4. Cv = lam v. Also v is not in H0, because M_4 cap K = 0.
- (<=): (K1) and (K2) follow from C iota = tbar and A iota = Jbar. A basis of M_4 of gamma-eigenvectors with ker a
  first makes every a f_i lie in the earlier span. g = a f lies in G_xi because R(gamma a - xi a) f = 0 when a and gamma
  commute. R is injective on M_4 because v is not in H0. f_5 is down because R(P) = R(M_4).

A small point: (<=) uses W cap Q = U and dim Q_1(U) = x' + 2 as part of the setting. Both hold in the examples
(`logs/struct.log`).

### 3.3 Section 2 consequences [P, holds]

- ker Jbar = DQ/U, using Q in JW, so Q = J(DQ).
- dim(V_xi cap H0) <= 2, via the injection w -> (t - xi)w into Q cap (t - xi)F[t], which contains (t - xi)U. Hence
  dim V_xi <= 3 and rank(A|V_xi) <= 1.
- rank A = 2, so exactly two eigenvalues carry A.
- kappa is in H iff H0 is C-invariant, iff kappa has one eigencomponent.

All correct. Exactly as stated, each example has two eigenvalues of gamma on P with rank-1 a-blocks
(`logs/struct.log`: {0: (1, 0), 1: (2, 1), 3: (2, 1)} for cc_2_8, and {0: (3, 1), 1: (2, 1)} for cc0_2_9 with lam = 0).

### 3.4 Normal form X1, Lemma E, Proposition X1 [P, hold]

- r >= 2 holds because DU lies in W, inside tF[t].
- The order argument shows that an eigenvector class(Dy) with eigenvalue e != 0 has ord y > r. This gives both e = 0
  for the element of order r and **yc = class(g')**. The note's "Hence" covers the second step tersely; it is correct,
  because y = g + al w with ord y > r forces al = 0.
- The recurrence and the factorization (m - d)(m + d - r - delta) are correct, with gamma = (d - r)(d - delta).
- Lemma E is correct line by line, including the components at xi = 0 (where r >= 2 is used) and the case lam = 0.
- Proposition X1:
  - With 0, c, lam distinct, im A = <yc, v>, V_0 = <y0>, and dim V_c = dim V_lam = 2.
  - lam = c is excluded via Lemma E.
  - With lam = 0, dim V_0 = 3 and dim V_c = 2.
  - The component comparison of (C - c + A) h1 = (const) y0 + delta yc gives delta = 1 and h1_0 proportional to y0.
  - So V_c lies in H0, and H0 is C-invariant.

  All correct.

### 3.5 Lemma K and its Corollary [P, hold]

- T kappa = 0 puts gamma kappa in P cap K, so kappa lies in a single P_mu.
- Components of (a + gamma - c) g = theta kappa:
  - g_xi = 0 for xi not in {c, mu};
  - g_c is in L_c in both cases (mu != c, and mu = c, where S g_c = theta R kappa = 0);
  - g_mu = theta [kappa/(mu - c) - a kappa/(mu - c)^2].
- I verified (T - cR) phi = 0 and S phi = R g_c line by line.
- Corollary: if S_2 = P, every later candidate lies in N_c + P = P. So the basis cannot be extended past M_5, and W is
  not killable (m >= 8).
- The equivalence "S_2 = P iff every element of every N_c vanishes on U" is correct (tU from E_c, JU from L_c in N_c).
- **The reduction of T1k(3) to (R1) and (R2) is correct** [P].
- (R1) is proved for x' = 2 in case X1 [P]. (R2) is open [H]. Both hold in the five examples [X].

### 3.6 Section 0 [P, holds]

x = 6 occurs only as (n, x') = (4, 2), so the cap x <= 5 for kappa = 2 needs only T1k(3) for x' = 2.

### 3.7 Sweeps [from their logs]

My tally of `logs/sweep_*.log`:
- 305 spaces with x = 6, b = 3 and 360 with x = 5, b = 3; all have levels (3, 5), and none is killable;
- the block was confirmed modulo 1000003 in 266 and 300 of them; the other 39 and 60 are lam = 1/2;
- 286 records are degenerate (b <= 2);
- **9 records ended in an error** (IndexError in the construction, lam = 1/2, (r, d) = (2, 9), (2, 11), (4, 7)).
  The note does not mention these (minor).

I did not rerun the sweeps. The 665 closures are check B's code ([X] by their run). My own closure covers the five
examples that are checked one by one.

### 3.8 Corrections for `h1_t1/NOTES.md`

- **HT-1 (main).** Summary item 1 (last sentence) and Section 5 say: "a block of this kind needs W to contain
  DQ_1(U) (Lemma B), which random spaces of the families never do". **The reason is wrong for the chain family.**
  - `rblocks.py` (workstation, two seeds, `logs/rblocks_s11.log`, `logs/rblocks_s12.log`) draws new random first
    blocks, exactly over Q, in the 13 b = 3, x >= 5 chain spaces of `partial_b3_chain.log` that had blocks of 4. These spaces were
    rebuilt from their `desc`, and none of them has a random `mix` row.
  - **All 156 random first blocks of 4 have D Q_1(U) inside W** [X], and none is followed by a down stage.
  - Already for the space as a whole, W** = {u in W: u', tu' in W} is nonzero, with an element of top degree, in all
    54 b = 3, x >= 5 chain spaces and all 30 gap-family spaces of those logs (`logs/wss.log`).
  - The actual obstruction: **all 13 spaces have dim S_2 = 4 < 5** [X] (`logs/s2_chain.log`). By Lemma A (i), a block
    of 4 followed by a down stage needs P = M_5 inside S_2 (dim 5). For some blocks b'' = 3 also rules it out
    (`logs/diag_blocks.log`).

  My blocks are new random blocks in the same spaces, not the identical blocks of [HN]. The dim S_2 argument
  does not depend on the block, so it is exact for all of [HN]'s 78 chain blocks. The 60 pointmix blocks are
  untested (spaces not logged).

  Suggested replacement: "A block of 4 followed by a down stage needs P = M_5 = Q_1(U)^perp inside S_2 (so
  dim S_2 >= 5), b'' = 2, and D Q_1(U) inside W (Lemmas A, B). In the 13 chain spaces of [HN] that had blocks of
  length 4, dim S_2 = 4 [X, check A], so the 78 blocks there could not be followed by a down stage. The 138 blocks
  were therefore not evidence for T1(3)."
- **HT-2.** Summary item 2: "with condition (H) of [IP] true" is supported only for the examples checked one by one
  (Section 4 says so correctly; the sweep does not compute (H)). Confirmed here for the five examples [X]. Qualify
  the summary sentence.
- **HT-3.** Section 1 should say explicitly that [HN] Lemmas A and B are applied to non-killable spaces, and why that
  is valid (HN-4).
- **HT-4** (minor). "Cases K2, K3" of x' = 1: K3 is never defined. Section 4 mentions the 9 failed sweep
  records only implicitly ("the remaining constructions are degenerate (b <= 2; 286 cases)").

## 4. What `h1_next/NOTES.md` should say about T1(3)

Suggested replacement for Status item 5, first bullet, and the matching text in Sections 5 and 6:

> **T1(3)**, as first stated (local: for b = 3, a first block of length 4 is never followed by a down stage while
> W(4) != 0), **is false** [X, `../h1_t1/NOTES.md`, confirmed by `../checks/h1_next_t1_a/`]. There are exact
> counterexamples with x' = 2 (x = 6) and x' = 1 (x = 5), none of them killable. What the cap needs is
> **T1k(3) [H]**: *in a kill* with b = 3, a first block of length 4 is never followed by a down stage while
> W(4) != 0. For the cap x <= 5, only x' = 2 is needed. T1k(3) follows from (R1) and (R2) of `../h1_t1` Section 6 [P].
> (R1) is proved for x' = 2 in case X1, and (R2) is open. The data "no counterexample in 138 blocks" are not evidence:
> in the 13 chain spaces that produced 78 of them, dim S_2 = 4 < 5, so no block of 4 there can be followed by a
> down stage [X]. The same holds for "no down stage after a first block of length >= 2b - 2" for b >= 4 (not
> examined). The gains table is conditional on T1k(3) (row "5, 12") and on T1k(3) with T2 (row "4, 12").

The same qualification applies to T1(b) in the same bullet, and to Section 4's sentence that Lemmas B and C "cannot be
tested". Lemma B is now tested (2.3).

## 5. Reproduction, compute

Run from this folder (laptop, each under one minute):
- `python3 -B mycl.py FILE ...`
- `python3 -B blocks.py WFILE UFILE NODES SEED`
- `python3 -B lemAB_struct.py WFILE UFILE NODES`
- `python3 -B sparse_n.py`, `pm_block.py`, `sharp_ctrl.py`, `cc_formula.py`
- `python3 -B wstar.py`, `wss.py`, `s2_chain.py`, `diag_blocks.py 2 5`
- `python3 -B tally_logs.py`
- `python3 -B alg_test.py SCRATCHPREFIX`
- `python3 -B gains_mine.py 5 12` and `4 12` (about 37 s each)

Workstation: `rblocks.py 6 11` on core 63 and `rblocks.py 6 12` on core 7. Each was launched with
`nohup setsid taskset -c CORE`, `ulimit -v 16000000`, single-threaded, with PIDs recorded. Both finished in about 10
minutes. Peak memory was not measured; these are single-threaded Python runs with sympy on matrices below 30 x 30.
The workstation copy has been removed, and its logs are in `logs/`.

Both cores (63, 7) are free. No job is running. No Runge-Kutta method was computed.
