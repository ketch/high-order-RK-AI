# Check "a" of `../../growth13/NOTES.md` (N(g,h) from six local rules; d_(k+2) >= d_k + 7 for k >= 37)

Date: 2026-12-10. Check by one AI agent that did not write the notes (checker "a"; `../growth13_b/` was not read). Not peer
reviewed, not formalized. Complete (Sections 0 to 5).

Labels: [P] proved (or verified) by hand here; [X] exact computation (integer counts); [Q] quoted from a checked file, not proved again.
Notation as in the notes: d_k = dim F_k; alpha, beta, rho = stages of order exactly k, exactly k+1, >= k+2; R_j(s) the rows on the
stages <= s orthogonal to F_j; X(s) the rows of R_k(s) that act as 0 on V_k (polynomials of degree <= k vanishing at 0); U_j(s) the
elements of V_j killed by R_j(s); x = dim U_k(s), b = dim U_(k+1)(s) - x, kappa = b - 1; "new", "down", "old" as in [S2], Section 1.
N(g,h): the largest number of new stages that the rules allow when there are g alpha and h beta.
[S2], [CS2], [G10], [CK10], [G11], [CK11], [G12] as in the notes; [CK11b] = `../growth11b/CHECK.md`, [CK12a], [CK12b] =
`../growth12a/CHECK.md`, `../growth12b/CHECK.md`.

## 0. Reruns

- `python3 -B count13.py` (2 s) and `python3 -B bounds13.py` (57 s), run in `../../growth13/`: output identical to the logs there
  (`logs/count13_rerun.log`, `logs/bounds13_rerun.log`).

## Verdict

- **All six rules hold in the generality in which `count13.py` uses them** (every pair (g,h), every state at which the program
  applies them). For each rule I read the source proof and its check(s); every hypothesis used concerns only the stages <= s
  (or only the U-side at the state s, or only the last pivots), never the total numbers g, h of alpha and beta (Section 1).
- **`count13.py` implements the six rules as stated.** It contains **one spurious rule**: a hidden default of at most 99 rows while
  X = 0 (`rows.get(..., 99)` in `allowed`). It makes N too small (unsound) at some pairs with g+h = 12 (for example N(9,3) = 195
  instead of 196), but only at values N >= 136, which no stated result uses (Section 2). It should be removed.
- **The N values of the notes are established [P]** (from the quoted lemmas, by an exact count that I reproduced with my own
  program, `own13.py`): N(2,4) = 18, N(3,3) = 28, N(3,2) = 21, N(4,2) = 36, N(2,5) = 23, N(3,4) = 35, N(4,3) = 46, N(5,2) = 55;
  hence **d_(k+2) >= d_k + 7 for every k >= 37** with 2(k+1) <= p, at every end, for tableaux with the fewest stages.
- **The stage bounds are established [X]** (given the N values): my own minimization (`mybounds.py`) gives the same improved
  orders and values as `bounds13.py` at all orders 18 to 100 (135 at order 48, 258 at 80, 349 at 100), and reproduces the stored
  table `figures/lower_bounds.txt` with the old conditions.
- **FUTURE_TASKS.md is out of date, as the notes say:** the checked count of [S2]/[CS2] already gave d_(k+2) >= d_k + 7 for k >= 42
  (max N over the pairs with g+h <= 6 is N(4,2) = 41), not only from k = 55 (Theorem 1 of `superlinear/PROOF.md`). This was not
  stated anywhere before (grep of FINDINGS.md and the notes).
- **One false sentence in Section 1 of the notes** (motivation, not used for any result): "Excluding only (3,3) and (2,4)
  (together with (2,2), (2,3)) already gives an average of at least 3.5 per degree" and "(3,2) ... need not be excluded for the
  asymptotic rate". Counterexample: the increments 3, 2, 5, 3, 2, 5, ... use only the pairs (3,2), (2,5), (5,3), and average
  10/3 < 3.5. The grouping argument needs (3,2) excluded too ("a 3 is followed by at least 4"). The stated consequence "at least
  3.5 per degree from degree 29 on" is correct, because N(3,2) = 21 < 29.
- Two inaccuracies in `count13.py`'s docstring (Section 2). No other error found.

## 1. The six rules: hypotheses of the source proofs

General facts used below: an event of the count is a last stage of R_k; every alpha and every beta is one (they are not pivots of
F_k); pivots of F_k change nothing. A beta or rho stage carries a row of R_(k+1) ending there (a rho one of R_(k+2)). The count is
an upper bound if every rule removes only transitions or continuations that are impossible in every minimal tableau, so each rule
must hold at **every** state where the program applies it, for every (g,h). In the program the states "X = 0, a alpha and b beta
used" are exactly the prefixes with a alpha and b beta, all new (an old alpha or a down stage makes X != 0, (c) of [S2]).

| rule | source; checked by | hypotheses that the proof uses | where count13 applies it | verdict |
|---|---|---|---|---|
| last | [CK11] 2.2; used in [CK12a] 2.4; same argument as the Lemma of `growth/PROOF.md` (line 52) | (F1) of `growth/PROOF.md` for F_j, F_(j+1), j <= p-1 (all three types); fewest stages | every beta event while an alpha is still to come | holds for all (g,h), proved again here [P] |
| m2 | [G10] Lemma 6 ([CK10] 1.3, ChatGPT); Lemma 6' = [CK10] 2.2 (also [CK12a], [CK12b]) | X(s) = 0 (X(s-1) = 0 for 6'); exactly two alpha and two beta <= s; stages in (M,s] all rho; (Q2) = [S2] Lemma 3 (one beta); (Q3) in the strong form ([CS2], [G11] Lemma 1, any h); (Q6), (F2), (N); k >= 5 | X = 0, two alpha and two beta used; rho down stage at such a state | holds for all (g,h) |
| m3 | [G11] Lemma 3 ([CK11] twice: a, b) | X(s) = 0; exactly two alpha and three beta <= s; Lemma 1 of [G11] before M; [G10] Lemma 6 at M-1; [G11] Lemma 2 ((4.3)); (Q6); k >= 6 | X = 0, two alpha and three beta used | holds for all (g,h) |
| l45 | [G10] Lemma 4 (ii), repaired in [CK10] 2.1 and independently by ChatGPT; [G10] Lemma 5 ([CK10] 1.2) | Lemma 4: b(s) = 2, no alpha after s; only the U-side (Lemmas 1-3 of [G10], (Q4), (Q5)) and U_k(n) = 0 (2k <= p). Lemma 5: b(s) = 2, F_(k+2) exhausted at s; U_(k+1)(n) = 0 (2(k+1) <= p) | every state with kappa = 1 and no alpha to come (cap 4); also no beta to come (cap 2) | holds for all (g,h); "no beta and no alpha to come" gives "F_(k+2) exhausted" by `last` |
| fxi | [S2] Lemma 4 case (a) ([CS2]); [S2] Lemma 2; the line "one alpha, beta, rho" of [G10], Section 5 | first three rows of R_k alpha, beta, rho with X = 0 at the rho; later states only need b = 1 | from a new rho that is the third row after alpha, beta (X = 0); returns 0 at every later state with kappa = 0 | holds for all (g,h), proved again here [P] |
| abr | [G12] Section 3 (b) ([CK12a], [CK12b]) | rows alpha, beta only, X(s-1) = 0, s a rho; (Q6) and injectivity of A at s ([CK10] 2.2); (N); k >= 3 | rho down stage as the third row after alpha, beta | holds for all (g,h), proved again here [P] |

Details.

**last [P].** Let tau be the last pivot of F_j and y in F_j start at tau. Ay and (C - c_tau)y lie in F_(j+1) (F4) and start after
tau; by (F1) (j <= p-1) they are not both 0. So F_(j+1) has a pivot after tau, which is not a pivot of F_j. With j = k: the last
alpha is after every pivot of F_k; with j = k+1: the last beta is after every pivot of F_(k+1), so after every alpha and every
pivot of F_k. Nothing about g, h is used (only h >= 1, g >= 1). The program implements the first half (no last beta while an alpha
is to come); the second half is used to justify the cap 2 of l45.

**m2.** Lemma 6 of [G10]: M = the last of the four special stages; the bound e0 <= 1 uses (Q2) (one beta before the rho, for
any number of alpha) and (Q3) at M-1; on Q = R_(k+1)(s)/G all rows come from rho stages in (M,s], so they lie in R_(k+2)(s)
and (Q6) gives A^2 = 0, AC = CA. Every step is about the stages <= s. In [G10] (Q3) was quoted in the form of [S2] Lemma 4,
which needs h <= 2; for h >= 3 the strong form is needed, which is [CS2] "Stronger Lemma 4" (k >= 5) = [G11] Lemma 1 (k >= 6),
checked in [CK11]. The notes say this ([CK11], "Quoted facts with three beta", says the same). Lemma 6' ([CK10] 2.2): its three
facts at s ((Q6) for R_(k+2)(s), injectivity of A, A^2 = 0 and AC = CA on Q') use X(s-1) = 0 only; the two cases e0 = 0, 1
use the form (4.3) and the independence of y'(xi), y'(0), y(xi), (Jy)(xi), (J^2y)(xi) on V_k (k >= 5). Local.
Program: `rows[(2,2)] = 7` is checked for every state with X = 0, au = 2, bused = 2; Lemma 6' forbids `rd` at such a state when
the rows before it are >= 7. Both agree with the statements (Lemma 6' bounds R_k(s) including the down row by 7).

**m3.** [G11] Lemma 3: M = the last of the five special stages is a beta (Lemma 1 before M, or `last`); dim R_k(M-1) <= 7 by
[G10] Lemma 6; G = R_(k+1)(M), Y = R_(k+2)(M); after M only rho, so Q = R_(k+2)(s)/Y; the bounds dim K1 <= 2+e0, q <= 4,
and the exclusion of twelve rows use (Q6), injectivity, (4.3) ([G11] Lemma 2) and (N). Local. Program: `rows[(2,3)] = 11` at
X = 0, au = 2, bused = 3.

**l45.** [G10] Lemma 4 (ii) and its repair ([CK10] 2.1): the proof follows the U-side from s on: functionals of new beta or rho
stages satisfy (2.1) (their rows are in R_(k+1)), down stages give W = t^dP_m (Q4), multiplicities from (Q5). The number of
beta, and the stages before s, do not enter ([CK11] states the same). Lemma 5: columns in F_(k+2) that vanish on the stages <= s
are 0 when F_(k+2) is exhausted at s; then (3.1) for the stages after s. Again nothing about g, h or the prefix. The cap is applied
to the number of further new stages, which is at most x(s) because every new stage lowers x by 1. In the program the cap is
applied at every state with kappa = 1 and no alpha to come (also at states with X = 0, which cannot occur with g >= 2).
F_(k+2) exhausted at s: all pivots of F_(k+2) are alpha, beta or pivots of F_k; with no alpha or beta after s, `last` puts all
pivots of F_k before the last beta, which is <= s.

**fxi [P].** Rows r1 (alpha), s1 (beta), s2 (rho, in R_(k+2)), X(s) = 0. s1A = r1 (scaled; A injective, (d) of [S2]),
s1C = xi s1 + theta r1, s2A = s1, s2C = c s2 + y s1. (3) of [S2] (needs X(s) = 0): c s1 + y r1 = s1C + r1, so c = xi,
y = theta + 1. The last stage of s1 has the node xi, so the entry of s2(C - xi) = y s1 there is 0: y = 0. So s2C = xi s2, and s2
acts on V_k as a multiple of f -> f(xi); xi = 0 would make s1 = s2A act as 0 on V_k, against X(s) = 0. Hence every later U_k(s')
lies in {f : f(xi) = 0}. If b(s') = 1 and U_k(s') != 0, then U_k(s') = t^dP_m ([S2] Lemma 2), which contains t^d with
t^d(xi) != 0. So x(s') = 0 and no new stage follows. Uses only the first three rows; the program sets the flag only for a new rho
at the state "rows alpha, beta, X = 0" and returns 0 at later states with kappa = 0.

**abr [P].** Rows r1 (alpha), s1 (beta), then s = rho with X(s-1) = 0. (Q6) and injectivity of A hold at s ([CK10] 2.2, first two
facts; they need X(s-1) = 0 only). R_(k+1)(s-1) = <s1>, so rhoA = s1 (scaled), rho(C - c) = la s1; (Q6) gives s1C = c s1 +
(la - 1)s1A; the node at the last stage of s1 is c, so la = 0 by (N): rhoC = c rho, s1C = c s1 - s1A. c = 0 would make s1 act
as 0 on V_k (rho kills all t^j, j >= 2), against X(s-1) = 0. So rho, s1, r1 act as multiples of I_0(c), I_1(c), I_2(c), which are
independent on V_k for k >= 3 (on t^j: c^j, c^(j+1)/(j+1), c^(j+2)/((j+1)(j+2)); a relation is a polynomial of degree <= 2 in j
with k zeros). So X(s) = 0 and s is not a down stage. Local. In the program it forbids `rd` at the state with rows alpha, beta.
(It changes no value of N for g+h <= 10, `logs/ablation.log`: it is implied by the other rules there.)

**Base rules** ((a), (b), (c), L1, L2, L3 with 2, L4 strong) are those of `count_own.py` [CS2], for every (g,h) there; L4 strong is
[CS2] "Stronger Lemma 4" and [G11] Lemma 1 (checked twice). Range: all rules need at most k >= 6 and 2(k+1) <= p (Lemma 5,
U_(k+1)(n) = 0), and the stated N values are far above 6.

## 2. The program `count13.py`

*Line by line.* The event model is that of `count_own.py` ([CS2]) in other variables: `au`, `rows` (alphas and rows while X = 0)
replace `rows` (string) and `dimV1`; L3 is `rows - au > 2` with one beta (the non-alpha rows are the rows of R_(k+1) while X = 0),
L4 strong is `rows > 3` with one alpha. The six flags are implemented as in the table of Section 1 and nothing more, **except**:

1. **Hidden 99-row bound.** `allowed` tests `t.rows > rows.get((t.au, t.bused), 99)`, so every state with X = 0 and more than 99
   rows is forbidden, with or without flags. This is not a proved rule. Effect [X] (`compare.py`, `logs/compare.log`): without new
   rules count13 differs from `count_own.better` (and from `count_own.strong`) at (6,6), (7,5), (8,4), (9,2), (9,3), (10,2)
   (136 vs 137, ..., 217 vs 221); with all rules it gives 153, 174, 195 instead of 154, 175, 196 at (7,5), (8,4), (9,3). With the
   default replaced by 10^9, count13 equals my program at all 45 pairs with g+h <= 12, with all rules, with none, with each rule
   alone and with each rule left out. **No stated result is affected**: the wrong values are all >= 136, and `bounds13.py` uses N
   only through min(k, p-k) <= N(g,h) with k <= 50 (orders <= 100); the notes quote no N above 55. Fix: replace 99 by a large
   number (and in `make`, `rows.get((2, 2), 99)`, `rows.get((2, 3), 99)` likewise, though these are harmless).
2. Docstring: "with 'last','m2','l45' N(2,2) = 8 ([CK10] cases.py)" is not what the code checks; the code uses 'last', 'm2',
   'l45', 'fxi'. Without 'fxi' the value is 9 (`logs/section3.log`). ([CK10] `cases.py` uses the line "one alpha, beta, rho:
   W = 0", which is fxi.) The NOTES state the control correctly.
3. Docstring: the rows of the controls are printed with `trace=True`, fine; `caps` and `rows` options are only for hypothetical
   rules (Section 3 of the notes) and are not used for any stated value.

*Own program [X].* `own13.py` imports nothing from the repository and keeps the first two rows as a string (for fxi, abr) and
the numbers of alpha, beta, rows while X = 0. Results (`logs/own13.log`, `logs/compare.log`):

| | (2,2) | (2,3) | (2,4) | (2,5) | (3,2) | (3,3) | (3,4) | (4,2) | (4,3) | (5,2) |
|---|---|---|---|---|---|---|---|---|---|---|
| no new rule (= `count_own.better`, all 45 pairs g+h <= 12) | 13 | 18 | 23 | 28 | 25 | 32 | 39 | 41 | 50 | 61 |
| all six rules (= count13 without the 99 default, all 45 pairs) | 8 | 13 | 18 | 23 | 21 | 28 | 35 | 36 | 46 | 55 |

Both rows agree with the table of the notes. Max over the pairs with g+h <= 6: 36 (41 without the new rules).
*Which rules matter* (`logs/ablation.log`, pairs with g+h <= 6; value without the rule): last: (4,2) 37. m2: (2,2) 11, (3,3) 30.
m3: (2,3) 14, (2,4) 19. l45: all six pairs (12, 16, 20, 23, 30, 38). fxi: (2,2) 9, (3,2) 22, (4,2) 37. abr: none (also none of
the 28 pairs with g+h <= 10). So k >= 37 rests on last, l45 and fxi (for (4,2)), and the value 28 for (3,3) on m2 and l45.

*Controls.* The control "without new rules = count_own.better for g = 2..5, h = 2..6" holds, and with the 99 default removed it
holds for all 45 pairs. It is meaningful: it shows that the base model is the checked one. The controls N(2,2) = 8 and
N(2,3) = 13 agree with the logs of [CK10] `cases.py` (8, "with the repaired Lemma 6") and [CK11] `cases11.py` (13). They test that
the generalized rules reduce to the checked case analyses for g = 2, h = 2, 3; they cannot test the generalization to g >= 3 or
h >= 4, which rests on Section 1.
Worst sequences: the four sequences in the notes are those printed by the program; each step was checked against the rules by hand
for (2,4) and (3,2) (16 rows with X = 0 for (2,4): 7, then 11 at three beta, then 4 = 2 kappa, a down stage, Lemma 5 cap 2).
Section 3 of the notes (hypothetical): N(2,4) = 17, 16, 15 for a row bound 15, 14, 13 confirmed (`logs/section3.log`).

## 3. Stage bounds

`bounds13.py` uses the conditions of `growth12/count12.py` (d_5 = 5, rows without end column 7, d_9 >= 14, d_10 >= 17 for
p >= 20, no (2,2) for k >= 8, no (2,3) for k >= 13, Theorem 1 of `superlinear/PROOF.md`, min(k,p-k) <= N(g,h)), with
N = min(count13 table, count.N, count_own.better table); increments 2..12; forward sets (40 smallest per last increment) and an
exact backward recursion, which agree. I compared it line by line with `count12.py`: the same bound formula and floors.

*Own minimization [X]* (`mybounds.py`, `logs/mybounds.log`): exact sets of (d, last increment) up to degree 10, then least d per
last increment; increments 2..20; N from `own13.py` (no 99 default) and the checked table. Results:
- old conditions reproduce `figures/lower_bounds.txt` at all orders 18..100 (order 18 from a separate proof, as in `count12.py`);
- new bounds equal those of `logs/bounds13.log` at every order 18..100: 135, 140, 143, 147, 150, 154, 157, 161, 164 at orders
  48 to 56; no change at 57 to 65; better at every order from 66 to 100 (258 at 80, 349 at 100);
- the same with N for g+h <= 14 instead of 12, and with increments up to 20 instead of 12.
The pairs used have k+2 <= q, so 2(k+1) <= p-2 and all rules apply (Section 1), at both ends (the sources are stated for all
three types of [S2]/[G10]).

*FUTURE_TASKS.* It says that Theorem 1 of `superlinear/PROOF.md` gives 7 per two degrees "only from degree 55 on" (j+1 <=
delta^2+3delta+1 with delta = 6 gives j <= 54: correct for that theorem). The checked count already gave more: the maximum of
count_own.better over (2,2), (2,3), (2,4), (3,2), (3,3), (4,2) is 41 (at (4,2); (3,3): 32), so d_(k+2) >= d_k + 7 for k >= 42 (with
min(k,p-k) >= 42). I found no earlier statement of this (grep for "d_k + 7", "N(4,2)", "N(3,3)" in FINDINGS.md and the notes).
With growth13: k >= 37. The stored table is reproduced with count_own.better alone (`mybounds.py`), so these values were
implicitly in it, as the notes say ("already used"; `count12.py` writes the table with count.N in its forward minimization and
checks it with count_own.better in the backward one for orders <= 60).

## 4. Not checked

- The quoted lemmas themselves ([G10] Lemmas 4 (repaired), 5, 6, 6'; [G11] Lemmas 1-3; [S2]) were not proved again, only their
  hypotheses read (Section 1). last, fxi, abr were proved again here (short).
- The worst sequences for (3,3) and (4,2) were not followed step by step by hand (they come from two programs that agree).
- Nothing in Section 3 of the notes ("What remains") was checked beyond the hypothetical counts.

## 5. Files and how to reproduce

Laptop, one thread, each under 1 minute except `compare.py` (about 4 minutes; the slow part is count_own.better). `own13.py` peaks
at about 0.5 GB.

    python3 -B own13.py         logs/own13.log         own count, tables, rule ablation (4 s)
    python3 -B compare.py       logs/compare.log       own13 vs count13 vs count_own, all 45 pairs g+h <= 12
    python3 -B mybounds.py      logs/mybounds.log      own minimization of the stage bounds
    (one-line runs)             logs/section3.log, logs/ablation.log, logs/strong_vs_notes.log
    reruns of growth13          logs/count13_rerun.log, logs/bounds13_rerun.log

An error of my own on the way: the first version of `own13.py` kept the whole history string while X = 0 and needed 8 GB; it was
stopped after 3 minutes and replaced by the compact state. My second version had copied the default 99 from count13 and so agreed
with it at all pairs; the disagreement with `count_own.better` at large pairs showed the hidden bound.
