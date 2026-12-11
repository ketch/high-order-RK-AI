# Check B of `realization/h1_next/NOTES.md` and `realization/h1_t1/NOTES.md`

Date: 2026-12-11. Independent checker B (one AI agent). Not peer reviewed, not formalized.
Labels: [P] proved by hand (here: proof read line by line and re-derived, or proved again); [X] exact computation
over Q or Q-bar; [M] modulo a prime; [Q] quoted (file and place given); [H] hypothesis.
[HN] = `../../h1_next/NOTES.md`, [T1] = `../../h1_t1/NOTES.md`, [IP] = `../../h1_lemmaIprime/NOTES.md`
(checked twice), [H1N] = `../../h1/NOTES.md`, [G10] = `../../growth10/NOTES.md`. Notation of [HN] Section 1 and [IP] Section 1.

Order of work: own exact code first (Section 1), reproduction of the examples (Section 2), own survey (Section 3),
then the proofs (Section 4), then the conditional stage bounds (Section 5). I did not read the code of [HN] or [T1]
(apart from the command lines in their launch scripts and the log formats, to count records); `kx.py` uses no code
from [HN], [T1], check A or the earlier check B (`xclos.py`), whose exact closure [HN] and [T1] used.

## Verdict

**[HN]: holds with corrections. [T1]: holds with corrections.** No proof fails; every [P] statement I checked is
correct, with one small gap filled (T1-2) and one wording point (HN-4). The corrections concern the status of T1(3) in [HN] (refuted by
[T1] as a local statement, and the refutation is reproduced here exactly), statements of [HN] that [T1] made obsolete,
and the counts of [T1]'s sweep (each space is counted three times).

Points that are new here (not in either note): Lemma C does not need n < x and is confirmed exactly on kills of
the sharp examples; Lemma B's conclusions hold exactly in all 600 configurations of [T1]'s families (subcase (I) in
all); the X1 and K2 families have 270 and 330 distinct configurations in my parameter range, all with (R1), (R2)
and closure stopping at S_2 = P.

- [T1]'s local counterexamples to T1(3) are **reproduced exactly with independent code** [X]: `ex/cc_2_8` (x' = 2,
  x = 6) and `ex/x1_2_7_3` (x' = 1, x = 5), and the other four examples of [T1] Section 4, have a first block of four
  new stages (R injective) with nodes {0, 1, 1, 3} (resp. {0, 1, 1, lam}, {0, 0, 1, 1}) followed by a down stage, with
  W(4) = U; each stage was re-verified as a stage functional with history in the earlier span; none of the spaces is
  killable (levels 3, 5, closure 5 of 9 or 8). So **T1(3) as stated in [HN] is false**, and the cap x <= 5 for
  kappa = 2 needs the kill version T1k(3), which is not refuted.
- My own constructions of [T1]'s families (from the formulas of [T1] Section 4, not its code), with a wider parameter
  range, give 270 distinct configurations with x' = 2 (x = 6) and 330 with x' = 1 (x = 5), each with an exactly
  verified block of 4 + down stage; **(R1) and (R2) hold in all 600, the closure stops at S_2 = P (levels 3, 5), and
  none is killable** [X]. [T1]'s 102 + 120 distinct spaces are among the same families.
- Survey (own families, 1,420 spaces, exact): no killable space has x > 2b - 2 (587 killable, b = 2..6); **Claim D
  holds in all 316 kills with an early down stage and all 428 kill prefixes (block + down stage) found**, and fails
  locally (180 local pairs in non-killable spaces); **T2 holds in all 36 local instances**; Lemma A (iii) and its
  negative control behave as [HN] says. T1k(3) is vacuous on these data (no killable space with b = 3 and x >= 5).
- Proofs: [HN] Proposition 1, Lemmas A, B, C and the reduction of Section 5; [T1] Proposition R and its consequences,
  normal form X1, Lemma E, Proposition X1, Lemma K and its Corollary, and the reduction T1k(3) <= (R1) + (R2): all
  correct [P].
- Conditional stage bounds of [HN] Section 5 reproduced with the earlier check B driver (not `growth14/gains.py`):
  N(3,2), N(3,3), N(4,2) = 19, 26, 34 and 38 orders / gain 69 / 353 at order 100 with the cap 5; 18, 25, 33 and
  46 orders / gain 146 / 355 with the cap 4; the lists of orders agree entry by entry [X, conditional on T1k(3), resp.
  T1k(3) and T2].

Corrections (details in Section 6): [HN] HN-1 (T1(3) local is false; the table and Section 5 must be read with
T1k(3)), HN-2 (a data statement superseded), HN-3 (Lemmas B and C are testable, and pass), HN-4 (wording in Lemma B
(I)). [T1] T1-1 (counts: 102 and 120 distinct spaces, nine unreported generator failures), T1-2 (a one-line gap in the
normal form X1, filled), T1-3 (undefined labels), T1-4 (remark: Lemma K gives more than stated).

## 1. Own exact code and controls

`kx.py` (closure model over Q and Q-bar), `kills.py` (exact random kill sequences over Q), `partial.py` (first blocks
and down-stage tests), `cfg.py` (the configuration "block of n + down stage with W(n) = U"), `lemmaB.py`, `gen.py`,
`spaces.py`, `fam_t1.py`.

- W1 = W + JW + tW with an RREF basis; functionals are coordinate vectors; R, S, T are x-by-m matrices. A stage
  functional at c with history in V solves M(c) z = 0, z = (f, y), M(c) = M0 - c M1 (3x rows:
  (T - cR) f = 0, S f - R g = 0, (S + T - cR) g = 0, g = sum y_j V_j).
- All nodes: special nodes are the roots of the gcd of two random compressed determinants det(P M(c) Q) (Cauchy-Binet:
  every rank-dropping c is a root, so none is missed; spurious roots only add valid vectors). **Different from
  `xclos.py`**: an irreducible factor F of degree k > 1 is handled without arithmetic in Q[c]/(F): the kernel over
  Q of Z -> M0 Z - M1 Z C_F (Z an n-by-k matrix, C_F the matrix of multiplication by the root in the power basis) is
  the kernel of M(theta) written in coordinates, and the Q-span of its f-columns equals, over Q-bar, the sum of the
  f-parts of the kernels at the conjugate roots (Vandermonde). Generic part: kernels at r + 3 random rational points
  of generic rank r.
- Kill sequences (`kills.py`): at each step all nodes are computed for the current span M; a node and a random
  element of its stage-functional space outside M are chosen (modes rand / prefer down / prefer new / mixed);
  sequences that would need an algebraic node are flagged, not continued.

Controls [X] (`t_controls.py`, `logs/t_controls.log`; `logs/t_sparse.log`):
| space | x | b | levels | closure |
|---|---|---|---|---|
| sharp6 type: (J^2 w)(3) = (J^2 w)(7) = 0 in V_6 | 4 | 3 | 3, 5, 7 | 7/7 (killable, as [IP]) |
| check A's {w in V_4: w(1) = 0, (J^2 w)(1) = 0} | 2 | 3 | 3, 5 | 5/5 (killable, as [IP] Section 6) |
| [HN] `ex/ex_b3x4_pm` | 4 | 3 | 3, 4 | 4/7 (as [HN]) |
| [HN] `ex/ex_b3x3_sparse` | 3 | 3 | 2, 3, 5, 6 | 6/6, nodes 0 and 3/61 (as [HN]) |
| algebraic control: (J^2 w)(theta) = 0 at both roots of c^2 - 2, V_6 | 4 | 3 | 3, 5, 7 | 7/7, node factor c^2 - 2 found |

The configuration search has negative controls: [T1]'s `ex/neg_cc` (no block, closure 3, 4) and 8 perturbed X1 / K2
spaces with b = 3 (one coefficient of s2 changed): no block found in any (`logs/t_negctrl.log`), while the unperturbed
ones give blocks.

## 2. Reproduction of the examples

**[HN] Section 3.3, `ex/ex_b3x3_sparse`** (W = <2t^4 - 3t^7 - 6t^8, 2t^5 + 6t^8, 2t^6 + 18t^8>) [X]
(`t_sparse.py`, `logs/t_sparse.log`): x = 3, b = 3, no monomial, levels 2, 3, 5, 6 (killable), nodes 0 and 3/61,
dim S_2 = 3 and rank of R on S_2 = 2. With [IP] Lemmas 4, 5 (a first block lies in S_2 and R is injective on it)
this gives n <= 2 < x in every kill [P]. 12 exact random kills over Q all have the pattern NNdNdd, with n = 2,
x' = 1, b'' = 2: Claim D holds with equality (n = 2 = 2(b - b'')). Reproduced.

**[HN] Section 3.2, `ex/ex_b3x4_pm`** (W = {w in V_6: w(1) = 0, (J^2 w)(1) = 0}) [X] (`t_partial_pm.py`,
`logs/t_partial_pm.log`): x = 4, b = 3, closure 4 of 7 (levels 3, 4), not killable. Exact random first blocks: after
three new stages a down stage at the node 1 exists (in 7 of 8 blocks), with x' = 1, b'' = 2, so n = 3 > 2(b - b''),
and U = W(3) is killable in its own model (levels 2, 3). So "Claim D is not local" is confirmed exactly; and the
space is not killable, so this does not contradict Claim D. Reproduced (in [HN] this was [M] except the closure).

**[T1] Section 4, the local counterexamples to T1(3)** [X] (`t_cfg.py`, `cfg.py`; `logs/t_cfg_h1t1_ex1.log`,
`logs/t_cfg_h1t1_ex2.log`). For each of [T1]'s `ex/cc_2_8`, `cc0_2_9`, `x1_2_7_3`, `x1_2_8_3`, `x1_3_8_-1`,
`x1_2_8_0` my search builds, exactly over Q, a sequence f_1, ..., f_5 of stage functionals inside P = Q_1(U)^perp,
and then verifies from scratch, without using P: each f_i is a stage functional at its node with a history in
span(f_1, ..., f_(i-1)); R is injective on M_4; f_5 is down; W cap ker f_1 cap ... cap ker f_4 = U.
| space | x | x' | b | nodes of the block, then the down stage | W cap Q = U | (R1) | dim S_2 = dim P | levels | killable |
|---|---|---|---|---|---|---|---|---|---|
| cc_2_8 | 6 | 2 | 3 | 3, 1, 0, 1; 3 | yes | yes | 5 = 5 | 3, 5 | no |
| cc0_2_9 | 6 | 2 | 3 | 1, 1, 0, 0; 0 | yes | yes | 5 = 5 | 3, 5 | no |
| x1_2_7_3, x1_2_8_3 | 5 | 1 | 3 | 3, 1, 0, 1; 3 | yes | yes | 5 = 5 | 3, 5 | no |
| x1_3_8_-1 | 5 | 1 | 3 | 1, 0, -1, 1; -1 | yes | yes | 5 = 5 | 3, 5 | no |
| x1_2_8_0 | 5 | 1 | 3 | 1, 1, 0, 0; 0 | yes | yes | 5 = 5 | 3, 5 | no |
| neg_cc (control) | 6 | 2 | 3 | no block | | no | 4 < 5 | 3, 4 | no |
All six have no monomial, deg U = deg W and ord U = ord W + 1. The multisets of nodes agree with [T1]'s table
({0, 1, 1, lam} then lam; for lam = 0, {0, 0, 1, 1} then 0); the order differs, which does not matter. My
constructions of these spaces from the formulas of [T1] Section 4 (`fam_t1.py`) give the same spaces as [T1]'s
files (equal spans; `t_fam_t1.py`). (R2) here means S_2 = P: dim S_2 = 5 and P lies in S_2.

**[T1]'s saved sweep spaces** (`ex/sweep/`, 8 spaces; `t_sweepfiles.py`, `logs/t_sweepfiles.log`): the 5 with b = 3
have a verified block, (R1), (R2), levels 3, 5, not killable; the other 3 have b = 2 (degenerate), as in [T1]'s logs.

**Counting in [T1]'s sweep.** For fixed (r, d, lam) the space W does not depend on the choice of q: the q in
Q = Q_1(U) with q(lam) = 0 form a space of dimension dim Q - 1 = x' + 1 (evaluation at lam is not zero on Q in these
cases), which contains (t - lam)U (dimension x'); so s2 = q/(t - lam) is determined modulo U up to a factor, and
W = U + ... + <s2> is the same space [P] (for lam = 0 the same with q/t and ord q >= 2), unless the random q falls in
(t - lam)U, which makes s2 lie in U and the space degenerate (this happened once in [T1]'s logs: (r, d, lam) =
(3, 9, -1), seed 1, x = 5, b = 2). My generator confirms this
on all six examples (three random q each give one space, `t_fam_t1.py`). In [T1]'s logs every (r, d, lam) appears
with seeds 1, 2, 3: **the 305 records with x = 6 are 102 distinct spaces and the 360 records with x = 5 are 120
distinct spaces** (`logs` of [T1], counted here). Nine further records (lam = 1/2; (r, d) = (2, 9), (2, 11), (4, 7),
three seeds each) end with an IndexError of the generator and are not mentioned in [T1]; my own sweep covers these
parameters (Section 3.1).

## 3. Survey (own constructions and families, all exact)

### 3.1 [T1]'s constructions with a wider range (`sweep_t1.py`, `fam_t1.py`; workstation core 34)

My own implementation of [T1] Section 4 from its formulas: x' = 2 (case X1, c = 1, delta = 1) and x' = 1 (case K2,
mu = 1), r = 2..7, d = r + 3..14, lam in {3, -1, 2, 5, 1/2, -3, 0, 1, 7/3, -2/5, 4} (one random q each, which is no
loss, Section 2). For every space: x, b, monomials, W cap Q = U, an exact block of 4 new stages + down stage with
W(4) = U (search inside P, then independent verification as in Section 2), kappa, (R1), (R2) (S_2 = P), the exact
closure. Logs `logs/sweep_x2.log`, `logs/sweep_x1.log`; summaries `logs/summary_sweep_x2.txt`,
`logs/summary_sweep_x1.txt`.

| family | parameter triples | b = 3, no monomial | block verified | (R1) | (R2) | levels | killable |
|---|---|---|---|---|---|---|---|
| x' = 2 (X1), x = 6 | 495 | 270 | 270 | 270 | 270 | 3, 5 in all | 0 |
| x' = 1 (K2), x = 5 | 495 | 330 | 330 | 330 | 330 | 3, 5 in all | 0 |

The other triples are degenerate (b <= 2, or b = 1 with a monomial), among them every triple with lam = 1 = c (for
x' = 2 this is the excluded case lam = c of Proposition X1). All 600 configurations have deg U = deg W and
ord U = ord W + 1, and satisfy all conclusions of [HN] Lemma B in subcase (I) (`sweep_lemB.py`,
`logs/sweep_lemB_x2.log`, `logs/sweep_lemB_x1.log`, `logs/summary_sweep_lemB.txt`). This includes two of the three lam = 1/2
parameter pairs at which [T1]'s generator failed (the third is degenerate).
So [T1]'s Summary 2 is confirmed on a larger sample: **in all 600 distinct configurations of the two families the
closure stops at S_2 = P and (R1) holds** [X]; no configuration is killable. (These families are the only
configurations constructed so far; case X2 for x' = 2 and the other cases for x' = 1 have no examples; see the random
x' = 1 attempts below.)

Negative controls: 8 perturbed spaces with b = 3 (one coefficient of s2 changed) have no block (`t_negctrl.py`);
[T1]'s `neg_cc` has no block, (R1) and (R2) fail there (so these tests can fail).

Random x' = 1 attempts (`sweep_t1.py x1rand`, 400 draws: random u of order 2 or 3 and degree <= 9,
W = <u, u', tu', s1, s2> with s1 in {(tu')', u'', t u'', an eigen-element} and s2 an eigen-element at a random
node): 107 have b = 3, no monomial and x = 5, and none of them has a block of 4 + down stage with W(4) = <u>. So outside
the K2 recurrence no configuration was found; this is a weak negative result (random u only).

### 3.2 Random spaces: Claim D, T1k, T2, Lemma A (`survey.py`, `gen.py`; workstation cores 33, 34)

Own families (`gen.py`): kernels in V_k of 2 or 3 point conditions (J^j w)(xi) = 0 (`node`, `node3`), chains of such
conditions at 2 or 3 nodes (`chain`, `chain3`), two-node chains sized like the sharp examples (`sharp`, x = 4),
point conditions plus one sparse coefficient condition (`nodex`), spans of sparse polynomials (`sparse`), the gap
family {w: (J^j w)(xi) = 0, (J^(j+2) w)(xi) = 0} for k = 5..11 (`gap`) and k = 3..6 (`gapsmall`), random
combinations of point and derivative conditions (`pmix`), chains with derivative conditions (`chaind`). 1,420 spaces
without monomial with 2 <= b <= 7 (30 with an algebraic node). Exact closure for each; for each killable space 8
exact random kill sequences (modes rand, prefer down, prefer new, mixed) and 4 random first blocks with a test for a
down stage after every prefix. In a killable space every such (block, down stage) pair is the start of a complete
kill (a valid partial sequence extends greedily to the closure, which is W1\*) [P], so Claim D applies to it.
Non-killable spaces with b = 3 and 3 <= x <= 7 get 4 random first blocks each (local pairs).
Logs `logs/survey2_*.log`, summary `logs/summary_survey.txt`.

| quantity | count | result |
|---|---|---|
| killable spaces | 587 (b = 2: 155, 3: 284, 4: 117, 5: 24, 6: 7) | x <= 2b - 2 in all (b = 3: x <= 4) |
| complete exact kill sequences | 4,688 (8 more stopped at an algebraic node) | n <= 2b - 2 in all (Theorem 10) |
| sequences with an early down stage (n < x) | 316 (b = 3: 94; b = 4: 145; b = 5: 54; b = 6: 23) | **Claim D holds in all** |
| (block, down stage) pairs in killable spaces (kill prefixes) | 428 (b = 3..6) | **Claim D holds in all**; U = W(n) killable in all (restriction step) |
| of the 316: b'' = b - 1 | 116 | deg U = deg W, M_(n+1) vanishes on Q, dim P = n + 1 in all (Lemma A (iii)) |
| of the 316: b'' < b - 1 | 200 | deg U = deg W fails in 5 (negative control: the hypothesis matters, as in [HN]) |
| of the 316 | 316 | dim(Q^perp cap K) = b - b'' in all ([HN] Remark); lam <= b - b'' fails in 2 (as [HN]: the stronger bound is false) |
| T1(b) inside a kill (n = 2b - 2 < x) | 0 | no killable space has x > 2b - 2, so T1k(b) is vacuous on these data |
| local pairs, b = 3, x = 5, n = 3, x' = 2, b'' = 2 (T2 instances) | 36 (9 spaces, `gap` family) | **U = W(3) not killable in all 36 (T2 holds)** |
| local pairs with n > 2(b - b'') (b = 3) | 180 (n = 3) | local Claim D fails, e.g. 64 with x = 4, x' = 1 and U killable (as `ex_b3x4_pm`) |
| local pairs with n = 4 (b = 3) | 0 | as [T1] Section 5 says, random spaces do not contain DQ_1(U) |

The positive control for "U killable" with x' = 2, b'' = 2: {w in V_3: (J^2 w)(xi) = 0} is killable for xi = 1, 2,
-1, 1/2 (levels 2, 3, 4), while the other one-condition planes are not (`t_ctrl_b2.py`, `logs/t_ctrl_b2.log`).
So the T2 test can return "killable".

Limits: these are samples of my families; early down stages are found mostly with n <= 3 and x' <= 2, and the
killable spaces with b = 3 have x <= 4, as H1 predicts, so T1k(3) and the case "3 new, down, 2 new" of T2 cannot
occur inside a kill here. In [HN]'s data (modulo 41) the same holds. The data agree with [HN] Section 3 in every
qualitative point (Claim D everywhere in kills, not local, Lemma A (iii) with its negative control, the Remark,
lam <= b - b'' false).

## 4. The proofs

I re-derived each step before reading the next one; below, only what needs comment. "Correct" means: every step
checked, no gap.

### 4.1 [HN] Proposition 1 (Claim D implies H1) [P]

Correct. Two remarks. (a) Claim D is applied only at the top level of the induction (to the kill of W); the
induction hypothesis is applied to (U, Q_1(U)), which is killable by the restriction step ([IP] Lemma 7 / Theorem 11,
[H1N] Step 0), with 2 <= b'' <= b - 1 (b'' >= 2 because gap-1 spaces are not killable, [IP] corrected Theorem 11;
b'' <= b - 1 because Q_1(U) lies in W1(n+1)). (b) The induction stays inside the class "no monomial" (U lies in W),
so Claim D is needed only for killable spaces without monomial, which is what [HN] tested. Claim D must hold for
every kill of every such space, of every gap.

### 4.2 [HN] Lemma A [P]

Correct. (i): Z f_(n+1) = (a + gamma - c) g lies in M_n cap K = 0; Z = 0 on M_n by [IP] Lemma 5; P = M_(n+1) is
invariant; Lemma 4 applies; dim(P cap K) = 1 because R(P) = R(M_n); the eigencomponent argument puts g in L_c.
(ii): T e = R e_d and S e = R e_d / (d + 1) for e = e_(d+1); (gamma - (d+1) a) e lies in P cap K = <e>, so e lies in
one P_mu with a e = 0, and S e = R a e = 0 contradicts S e != 0. (iii): Q_1(U) lies in W1(n+1) (for u in U and
l <= n + 1: f_l(tu) = c_l f_l(u) = 0, f_l(Ju) = (a f_l)(u) = 0, and f_(n+1) vanishes on U because it is down);
equal dimensions when b'' = b - 1; then e_(d+1) would lie in P if deg U < d. The Remark (dim(Q^perp cap K) = b - b''
for any b'') is also correct: R(Q^perp) lies in the annihilator of U, which is R(M_n), and M_n lies in Q^perp.
Note: the proofs of (i) and (ii) do not use n < x; they hold for any down stage f_(n+1) after a block with R
injective on M_n (used in 4.4).

### 4.3 [HN] Lemma B [P]

Correct, including both subcases. Checked in detail: ker(a|P) = P cap Lambda (R injective on M_4 and a P in M_4);
dim ker >= 3 from a^2 = 0 and dim P = 5; Lambda in P iff Q in JW (annihilators in W1); DQ in W from J D q = q.
Subcase (I): Lambda = sum of the L_c = S_1 (gamma-eigenvectors of Lambda lie in L_c); f_0 in P_0 (T f_0 = 0 and R
injective on Lambda); f_0 not in a(P) (else Lemma 9 fails with v_0); ord U = o + 1 (else (o+1) e_(o+1) lies in P and
a of it equals f_0); R(a(P)) = annihilator of DQ (dimension 2 = x - (x' + 2)); W cap JW = DQ cap ker f_0;
Q_(>= o+2) = U_(>= o+2) + JU + tU (the t^(o+1) coefficient of an element of Q is that of its U-part);
D(Eu) = u' + t u'' gives t u'' in W. Subcase (II): Lambda = (M_4 cap Lambda) + <kappa>, rank of a on M_4 is 2.
**HN-4 (minor, wording).** For x' = 1, "W = <u, u', tu', tu''> + (one more element)" assumes that these four are
independent; the proof gives only that W contains them. They can be dependent: if u (order r, degree d) has
k(k - r) u_k = be (k - 1 - d) u_(k-1), then t u'' = (r - 1) u' + be (t u' - d u) [X, `t_b3.py`, three cases]. Whether such u
can occur in a configuration is not settled; the statement should read "W contains <u, u', tu', tu''>".
Exact test [X] (`lemmaB.py`; `logs/t_lemmaB_ex.log`, `logs/sweep_lemB_*.log`): Lemma B's conclusions (Lambda in P,
Q in JW, DQ in W, deg U = deg W, and in subcase (I) W + JW = W1, Lambda = S_1, ord U = o + 1,
R(a(P)) = S(P) = annihilator of DQ, W cap JW = (DQ)_(>o), t D^2 U in W) hold in all 600 configurations of
Section 2/3; all of them are in subcase (I). **So [HN]'s statement that Lemmas B and C "cannot be tested on
examples" is out of date** (Correction HN-3): [T1]'s configurations satisfy Lemma B's hypotheses.

### 4.4 [HN] Lemma C [P]

Correct. The steps: g not in a(M_n) (else f_(n+1) - u lies in L_c, in M_n); a(P) = a(M_n) + <g> of dimension b - 1;
f_0 not in a(P); Lambda = a(P) + <f_0>; Z f_(n+2) = theta kappa; theta = 0 leads either to f_(n+2) in P or to
f_0 = a v + al g' with al != 0, which contradicts Lemma 9 (c' = 0) or "f_0 not in a(P)" (c' != 0) by components;
c' = c would put kappa_c (= al f_(n+1) + an element of (M_n)_c, al != 0) in a(P), inside M_n. In addition, g' lies
in no L_xi (if g' were in L_xi, Z f_(n+2) = (xi - c') g' would lie in M_n cap K = 0), which is the reading of
"outside every L_c" in [HN] Status 4.
The proof does not use n < x (nor W(n) != 0), so Lemma C also applies to kills of the sharp examples, where
n = x = 2b - 2. Exact test [X] (`t_lemmaC.py`, `logs/t_lemmaC.log`): in 43 kills of four killable spaces with
x = 2b - 2 (b = 3: three spaces, b = 4: one) whose first block contains Lambda (lam = b), the down stage f_(n+1) has a
history in L_c (control, Lemma A (i)), and the next stage f_(n+2) has c' != c and no history in L_(c') cap M_(n+1),
as Lemma C says. (Kills with lam < b, 5 of 48, do not satisfy the hypothesis.)

### 4.5 [HN] Section 5 (reduction) [P]

Correct as implications: for b = 3 an early down stage has b'' = 2 and x' <= 2 (Theorem 6 for U, which has no
monomial), n <= 4; so x = 6 needs (4, d, 2), x = 5 needs (4, d, 1) or (3, d, 2) ([IP] Corollary 12 (c)). A statement
excluding "4 new, down" in a kill gives x <= 5; adding T2 gives x <= 4. **But T1(3) as stated (local) is false**
([T1], reproduced in Section 2), so the hypothesis of the first row must be T1k(3) (the same statement inside a
complete kill), and for the cap x <= 5 only its case x' = 2 is needed ([T1] Section 0, checked: x = 6 forces
(n, x') = (4, 2)).

### 4.6 [T1] Section 1-2: W cap Q = U and Proposition R [P]

W cap Q = U: R(Q^perp) is the annihilator of W cap Q in W\* (a functional on W vanishing on W cap Q extends by 0 on
Q to W + Q and then to W1), of dimension 4 = dim R(M_4). Correct.
Proposition R, both directions, correct. (=>): A, C are the transposes of a, gamma on P = M_5 = V\*;
(p, A iota w) = (a p)(w) = p(Jw) from R a = S; M_4 = v^perp with A v = 0 (a(P) in M_4) and C v = lam v (gamma M_4 in
M_4); kappa not in M_4 iff v not in H0. (<=): on P = V\*, R gamma = T and R a = S hold because C iota = tbar and
A iota = Jbar; an eigenbasis of M_4 with ker a first gives stage functionals (a f in G_xi since
R(a^2 + gamma a - xi a) f = 0) with histories in earlier spans; M_4 cap K = 0 because kappa(v) != 0;
f_5 is a gamma-eigenvector outside M_4 with history in a(P), inside M_4 (A v = 0), and R f_5 in R(P) = R(M_4); and
W(4) = U by dimensions.
Consequences, correct: ker Jbar = DQ/U (J injective, Q = J(DQ)); ker A = DQ/U + Fv, im A = Jbar(H0); dim of
V_xi cap H0 <= dim{q in Q: q(xi) = 0} - x' <= 2 (the map w -> (t - xi) w is injective), so dim V_xi <= 3, rank of
A on V_xi <= 1, and rank A = 2 forces exactly two eigenvalues to carry A; kappa in H iff C(H0) in H0 iff kappa is a
gamma-eigenvector (single eigencomponent).

### 4.7 [T1] Section 3: normal form X1, Lemma E, Proposition X1 [P, one step filled]

r >= 2, D-bar bijective, e = 0 for the eigenvector of order r, two zero eigenvalues give EU in U (monomials): correct.
**T1-2 (minor gap, filled).** The normal form says (t - c) g' lies in U, i.e. class(g') is the c-eigenvector of C on
DQ/U. The note does not say why. A priori class(t g') = al y0 + c class(g') (C y0 = 0 because Ew is in U), so
(t - c) g' - al w' lies in U. Its coefficient of t^(r-1) is -al r w_r (g' and t g' have order >= r, since g has order
>= r + 1), and elements of U have order >= r; so al = 0. With this, the recurrence
[m(m - r) - gamma - delta(m - r)] w_m = c(m + 1)(m - r + 1) w_(m+1), gamma = (d - r)(d - delta) and the ratio
(m - d)(m + d - r - delta)/(c(m + 1)(m - r + 1)) are correct (checked by expanding).
Lemma E: correct. t w'' = g' + (r - 1) w'; with h = iota(s) + be v, s in w'' + DQ,
(C - (r - 1)A) h = yc + class(t y) + be lam v with class(t y) in <yc>; the components xi not in {c, lam} give
A h_xi = 0 (xi != 0: invertible; xi = 0: r >= 2); so y0 = A h would lie in V_c + V_lam, which misses V_0 (both cases
lam != 0 and lam = 0 checked).
Proposition X1: correct. The three cases of lam (distinct from 0 and c; lam = c excluded because then 0 and c both
carry A and im A would meet V_0 in <y0>; lam = 0), yc = A h1 with h1 = iota(s1), s1 in g'' + DQ;
(C - c + A) h1 = (gamma - c nu0) y0 + delta yc, with gamma the constant of the normal form and nu0 the y0-coordinate
of class(s1 - g'') (I recomputed it); components give A h1_0 = 0,
A h1_c = yc, so delta = 1 and h1 = const y0 + h1_c; V_c = <h1_c, yc> and V_0 = <y0> lie in H0 (resp. lam = 0:
kappa vanishes on V_c), so kappa has one eigencomponent.

### 4.8 [T1] Lemma K and Corollary; the reduction T1k(3) <= (R1) + (R2) [P]

Correct. For any stage functional f at c with history g in P (no kill structure beyond P is needed: a, gamma are
defined on P, and R(a + gamma - c) g = (S + T - cR) g = 0), (a + gamma - c) g = theta kappa with kappa in one P_mu
(T kappa = 0); the components and phi = f + g_mu/(mu - c) + l_mu/(mu - c)^2 give (T - cR) phi = R g_mu +
R l_mu/(mu - c) = -theta R a kappa/(mu - c)^2 + theta R a kappa/(mu - c)^2 = 0 and S phi = R g_c, so phi is in N_c
(I recomputed both). Corollary: with S_2 = P, every stage functional with history in P = M_5 lies in P, so a kill
cannot have a sixth stage, while m = x + 3 >= 8. "Every element of every N_c vanishes on U" implies N_c in Q^perp
because h(tu) = c h(u) and h(Ju) = l(u) with l in L_c, inside N_c. So (R1) and (R2) in every configuration with
x' = 2 give T1k(3) for x' = 2, hence the cap x <= 5; with x' = 1 as well, T1k(3).
Remark: Lemma K with (R1) alone shows that every stage after the down stage lies in S_2 + P; so (R2) is exactly the
statement that S_2 adds nothing outside P.

## 5. Conditional stage bounds ([HN] Section 5) [X, conditional]

`gains_b.py CAP2 CAP3` runs the earlier check B driver `../h1_lemmaIprime_b/bounds_caps.py` (count13.make with caps,
bounds13 forward and backward minimization, never below `figures/lower_bounds.txt`; it does not use
`growth14/gains.py`, which [HN]'s `gains_t1.py` uses), for the proved caps (6, 12) and for the conditional caps, and
compares the two. Logs: `logs/gains_5_12.log` (laptop), `logs/gains_5_12_ws.log`, `logs/gains_4_12.log` (workstation).

| caps (kappa = 2, kappa = 3) | N(3,2) | N(3,3) | N(4,2) | orders improved over (6, 12) | sum of gains | first order | p = 100 |
|---|---|---|---|---|---|---|---|
| 6, 12 (proved, Theorem 11) | 20 | 27 | 34 | | | | 351 |
| 5, 12 (T1k(3), x' = 2 case) | 19 | 26 | 34 | 38 | 69 | 44 (120 -> 121) | 353 |
| 4, 12 (T1k(3) and T2) | 18 | 25 | 33 | 46 | 146 | 42 (113 -> 114) | 355 |

The lists of orders and values agree with `../../h1_next/logs/gains_t1.log` entry by entry (38 and 46 entries;
compared by a script).

Forward and backward minimizations agree in every run. The base row reproduces 351 at order 100, and the stored
lower bounds already contain the proved caps (the orders improved relative to the stored table and relative to the
caps (6, 12) are the same). **[HN]'s table is reproduced exactly**, including the lists of orders. The table is
conditional on T1k(3) (row 2) and on T1k(3) and T2 (row 3); T1(3) in its local form, which the table's labels name,
is false (Correction HN-1).

## 6. Corrections

### [HN] (`realization/h1_next/NOTES.md`)

- **HN-1 (substantive; status of T1(3)).** T1(3) as stated in Status 5 and Section 5 ("for b = 3, a first block of
  length 4 is never followed by a down stage while W(4) != 0", a local statement) **is false** [X]: [T1]'s
  `ex/cc_2_8` (x' = 2) and `ex/x1_2_7_3` (x' = 1) are counterexamples, reproduced exactly here with independent code
  (Section 2), and my own sweep gives 270 + 330 more (Section 3.1). None of these spaces is killable, so the statement
  that the cap needs, T1k(3) ("inside a complete kill"), is not refuted. The rows "T1(3)" and "T1(3) and T2" of the
  table in Section 5 should read "T1k(3)" (for the row x <= 5 only its case x' = 2 is needed, [T1] Section 0), and
  the sentences "T1(3) is local (it involves only the first block and the down stage)" and "a proof must use
  W(4) != 0" should say that a proof must use the stages after the down stage ([T1] Lemma K: with (R1) and (R2), the
  first stage after the down stage already lies in P). Likewise T1(b) for general b is false for b = 3 as a local
  statement; it is untested for b >= 4.
- **HN-2 (data statement superseded).** "No pair with n >= 2b - 2" (Section 3.2) and "no down stage was ever found after
  a first block of length >= 2b - 2 with W(n) != 0" (Status 5) are true for [HN]'s samples, but are not evidence for
  T1(3): such blocks need DQ_1(U) inside W (Lemma B), which the random families do not produce ([T1] Section 5).
- **HN-3 (minor; testability).** "Lemmas B and C cannot be tested on examples" (end of Section 4) is out of date:
  [T1]'s configurations satisfy Lemma B's hypotheses, and its conclusions hold exactly in all 600 of them
  (subcase (I) in every case; subcase (II) never occurred). Lemma C does not need n < x (Section 4.4 here), and
  holds exactly in 43 kills of sharp-type spaces with x = 2b - 2 (b = 3, 4).
- **HN-4 (minor; wording in Lemma B (I)).** For x' = 1, "W = <u, u', tu', tu''> + (one more element)" should read
  "W contains <u, u', tu', tu''>"; the four need not be independent (Section 4.3).

### [T1] (`realization/h1_t1/NOTES.md`)

- **T1-1 (counts).** Summary 2 and Section 4: "305 spaces with x = 6 and 360 with x = 5" are 102 and 120 distinct
  spaces; the three choices of q give the same space (Section 2, [P] and checked). "266 resp. 300" blocks confirmed
  are 89 and 100 distinct spaces. Nine records (lam = 1/2, (r, d) = (2, 9), (2, 11), (4, 7)) failed with an
  IndexError in the generator and are not reported; my sweep covers them: (2, 9) and (2, 11) give configurations
  with a block, (R1), (R2), not killable; (4, 7) is degenerate (b = 1). The conclusions do not change.
- **T1-2 (minor gap, filled).** In the normal form X1, the claim (t - c) g' in U (class(g') is an eigenvector) needs
  a one-line argument (coefficient of t^(r-1)); see Section 4.7. The statement is correct.
- **T1-3 (minor; references).** Section 7 cites "subcase (a) of NOTES Section 4" (`x2a.py`) and Section 6 names
  cases K2, K3 of x' = 1; subcase (a) and K3 are not defined in the note, and K2 only in passing (Section 4).
- **T1-4 (remark).** Summary 4 says that under (R1) and (R2) "no stage after the down stage can be new"; Lemma K and
  its Corollary prove more: no stage after the down stage exists (each lies in P = M_5).

## 7. Files and reproduction

All in `realization/checks/h1_next_t1_b/`. Python 3 with sympy (interpolation, gcd, factorization over Q); exact
arithmetic with Fractions.

| file | purpose |
|---|---|
| `kx.py` | own exact closure model over Q and Q-bar (all nodes; Kronecker form for algebraic nodes) |
| `kills.py` | exact random kill sequences over Q and the quantities at the first down stage |
| `partial.py` | random first blocks and down-stage tests in any space (local pairs; in killable spaces, kill prefixes) |
| `cfg.py` | exact search and independent verification of "block of n + down stage with W(n) = U"; kappa, (R1), (R2) |
| `lemmaB.py`, `sweep_lemB.py` | exact test of [HN] Lemma B's conclusions |
| `spaces.py`, `gen.py` | input format of the notes; own families of spaces |
| `fam_t1.py` | own implementation of [T1]'s constructions (X1, K2) from its formulas |
| `survey.py`, `summ_survey.py` | survey of Section 3.2 (one JSON line per space) and its summary |
| `sweep_t1.py`, `summ_sweep.py` | sweeps of Section 3.1 and their summary |
| `t_controls.py`, `t_sparse.py`, `t_partial_pm.py`, `t_cfg.py`, `t_fam_t1.py`, `t_sweepfiles.py`, `t_lemmaB.py`, `t_lemmaC.py`, `t_negctrl.py`, `t_ctrl_b2.py`, `t_b3.py`, `t_gen.py`, `t_kills.py` | single tests (Sections 1, 2, 4) |
| `gains_b.py` | conditional stage bounds (Section 5) |
| `run_ws.sh`, `run_ws2.sh`, `run_ws3.sh`, `run_ws4.sh`, `run_ws5.sh` | workstation launches (cores 33, 34; 16 GB cap; PIDs in the workstation's `pids.txt`) |
| `logs/` | all logs and summaries |

Reproduce: `python3 -B t_cfg.py cc_2_8 x1_2_7_3 neg_cc` (Section 2, about 10 s); `python3 -B sweep_t1.py x2 1`
(Section 3.1, about 20 min); `python3 -B survey.py FAMILY SEED N` (Section 3.2); `python3 -B gains_b.py 4 12`
(about 2 min). The first run of `survey.py node 11` (before partial blocks were added for killable spaces) is kept as
`logs/survey1_node_11_partial.log` (stopped by me, by its recorded PID, after 148 spaces; not used in the tables). The
core-33 loop of the second run was stopped (by PID) after the family `sparse`, and the last three families were
split over both cores (`run_ws5.sh`); `logs/job*.out` are the (empty) outputs of the launch shells.
Compute: workstation cores 33 and 34, one single-threaded process each, 16 GB virtual-memory cap; laptop runs under
one minute each except one gains run (about 100 s, one thread, little memory). No Runge-Kutta method was computed.
