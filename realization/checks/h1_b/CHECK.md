# Check B of `realization/h1/NOTES.md`

Date: 2026-12-11. Independent checker B (one AI agent). Not peer reviewed.
Labels as in the notes: [P] proved by hand, [X] exact over Q, [M] modulo primes, [N] numerical, [Q] quoted.
NOTES = `../../h1/NOTES.md`; [G10] = `../../growth10/NOTES.md`; [G14] = `../../growth14/NOTES.md`;
[G14B] = `../growth14_b/CHECK.md`.

Before reading the proofs in NOTES, I stated Lemma M and Theorem R from their statements and proved them from
[G10] Section 1 and Lemma 5, [G14] 3.1 and [G14B] Section 2 (Section 1 below). Then I compared. I wrote my own
closure and Lemma I code (`lemi.py`, mod p, all nodes of F_p), an exact checker (`verify_exact.py`, sympy) and a
model+ code (`plus.py`). I ran the author's `NL()` only at the end, on my counterexamples, as a cross-check.
Workstation runs: two cores, one single-threaded process each, 8 GB cap, peak RSS below 80 MB.

## Verdict

**Fails.** The [P] parts of NOTES are correct: Lemma M, Step 0, Step 1, Theorem R, and Lemma P. Corrections 4 and 5
below are minor. **However, Lemma I is false.** It fails for b = 3 at every x >= 5, and for b = 4 at x = 7, 8, 9 and 10
[P, X, M]. A one-line family of counterexamples, with a proof by hand, is given in Correction 1. So the reduction "H1 for
kappa = 2, 3 follows from Lemma I" (Status 3, Section 4, Corollary) is an implication from a false statement, and it
gives nothing. The weaker version for the cap x <= 5 (Lemma I for b = 3, x >= 6) is false too. **H1 is not refuted**,
however. No space tested here with x >= 2b - 1 is killable. For b <= 4 the closure stops at level 2 with
dim S_2 < x + b in every space tested, every counterexample to Lemma I included. (One b = 5 space reaches level 3,
and it is not killable either.) The reduction can perhaps be repaired (Correction 6).

**Corrections**

1. **Lemma I is false; a counterexample by hand [P], also [X].** Let xi != 0, k >= 7, and
   W = {w in V_k : w(xi) = 0, (J^2 w)(xi) = 0}, W1 = Q_1(W). Then x = k - 2. Also b <= 3, since dim Q_1(W) <= dim V_(k+1)
   = k + 1, and b >= 2 (see below), so x >= 2b - 1. W contains no monomial (t^a(xi) != 0). On W1 put
   h(u) = u(xi) and l(u) = (Ju)(xi) = int_0^xi u. For w in W:
   - l(Jw) = (J^2 w)(xi) = 0, and l((t - xi)w) = -int_0^xi (xi - s) w(s) ds = -(J^2 w)(xi) = 0. So l is in L_xi.
   - h((t - xi)w) = 0, so h is in E_xi. Also h(Jw) = l(w), so Sh = Rl, and h is in N_xi.
   - h(w) = 0, so Rh = 0. But h != 0 on W1, because h(Jw) = l(w), and l is not 0 on W: the functionals
     w(xi), (Jw)(xi), (J^2 w)(xi) are independent on V_3, already on t, t^2, t^3 (the determinant is -xi^9/720).
   So R is not injective on N_xi, and Lemma I fails, with a single node. (b >= 2: l and the lowest coefficient f_0 are
   in Lambda. If l = a f_0 on W1, then l(tw) = 0 on W. But l(tw) = xi l(w) - (J^2 w)(xi) = xi l(w), so l would be 0 on W,
   which is false.)
   Checks: `gap02.py` computes x, b and H_J exactly over Q. For xi = 1, 2, 3 and k = 5..14 it finds b = 3 with H_J
   true [X]. `verify_exact.py` repeats the whole computation exactly for xi = 1, 2 and k = 7, 9, 11 (`ex/gap_*.txt`). The nodes are {0, xi}, with dim L_0 = 1, dim L_xi = 2 (dim N_xi = 3). So
   sum dim N_c = 4 and the rank on W is 3. The closure is S_2, of dimension 4 < x + 3, modulo 41, 53 and 59, for every k
   from 4 to 14. Two such pairs of conditions, at xi and xi', give b = 5, and Lemma I fails there too.
   Other counterexamples, all exact over Q with `verify_exact.py` and failing modulo all 19 primes 31-113. The author's
   `NL()` (from `h1_lemI.py`) agrees on all of them (`cmp_author.py`):
   - `ex/exC_k8_x5_b3.txt` (b = 3, x = 5) and `ex/exD_k10_x8_b3.txt` (b = 3, x = 8). Both satisfy H_J. In both, the bad
     element is again the functional h that vanishes on W + tW, with Sh in R(L_c).
   - `ex/exA_k10_x7_b4.txt` (b = 4, x = 7, nodes 0, 1, 4).
   - `ex/exE_k11_x8_b4_pointmix.txt` (b = 4, x = 8). This is the kernel in V_11 of -3 I_1(5) - 2 I_2(-1), I_0(5),
     I_2(5), where I_j(xi) = (J^j f)(xi). It is the same mechanism at xi = 5: `certificate.py` gives h = I_0(5) and
     l = I_1(5) up to scale.
   The mechanism: if dim(W + tW) < x + b, then a nonzero h on W1 vanishes on W + tW. This h lies in E_c ∩ K for every c,
   and it lies in N_c as soon as Sh is in R(L_c). Every robust failure found has dim(W + tW) - x < b.
   Frequency [M] (failures that hold at every good prime of 31-113, among spaces with x >= 2b - 1 and no monomial):

   | family (Section 3) | b = 3 | b = 4 | b = 5 |
   |---|---|---|---|
   | backward steps from chain spaces (`backsharp`, mod 41) | 0 of 598 | 201 of 326 | 59 of 122 |
   | random chain spaces plus backward steps (`backchain`, mod 41 or 53) | 330 of 2,113 | 302 of 509 | 10 of 14 |
   | random point and integral functionals (`pointmix`) | 0 of 1,395 | 1 of 608 | - |
   | targeted local search (`climb`, stopped early) | 4 | 3 | - |

   NOTES' families never contain these spaces: chains use consecutive indices j0..j0+L, and this example skips index 1.
   Consequences for NOTES:
   - Status 3 and 4, Section 4 (Corollary) and Section 6: Lemma I cannot be proved. The Corollary is true only
     because its hypothesis is false.
   - "The missing piece is S_2 cap K = 0" (Section 4) is false, even under H_J. In exA, exC, exD and the family above,
     H_J holds and S_2 cap K != 0.
   - The weaker cap ("Lemma I is needed only for b = 3, x >= 6") is also false: take k >= 8 above, or exD.
   - The evidence "14,427 spaces, no exception except single-prime artifacts" is correct for NOTES' families
     (chains and random plays). Those families simply miss this mechanism.
2. **H_J is false in general for x >= 2b - 1 [X].** `ex/exB_k10_x7_b4_noHJ.txt` (b = 4, x = 7) violates H_J. Its pencil
   (T - cR) on Lambda is singular for every c, so L_c != 0 at every node, and Lemma I fails as badly as it can (rank 2
   on W). Its closure is 4 < 11 modulo 31-113. Lemma P stays correct, but its hypothesis can fail. (The coordinator
   reports the same about H_J from `../../h1b/NOTES.md`, with Laplace functionals; my own test of that family
   (`lap_own.py`) agrees: H_J fails there and Lemma I holds there.)
3. **Section 5, "Lemma I holds iff the closure stops at 5 < 8 ... both directions": not true in general [M, X].**
   In all the counterexamples of Corrections 1 and 2, Lemma I fails but the closure stops at S_2, with dim S_2 < x + b.
   The hypothesis of Theorem R is sufficient but not necessary. (For NOTES' five single-prime cases the statement is
   correct as data.)
4. **Corollary, case b' = 2 (minor, [P]).** [G10] Lemma 5 is stated for b(s) = 2. Here b(s) = 3 or 4 and only
   b' = dim Q_1(W) - x = 2, so the lemma does not apply as stated. Its proof does carry over. Restrict the f_i to
   W1' = Q_1(W). They still satisfy (iii) and (iv), and they still span W1'*. Let W(i) = U_k(i) and
   W1'(i) = U_(k+1)(i) cap W1'. Then Q_1(W(i)) is contained in W1'(i). A "down" stage relative to W1' before W is killed
   would give dim Q_1(W(i)) <= dim W(i) + 1. Then W(i) = t^d P_m by (Q4), which contains a monomial, and that is
   impossible since F_(k+2) is still exhausted at i. So, until W is killed, the span S of the earlier restricted f_j
   is independent on W. This is all that the coefficient comparison in the proof of Lemma 5 uses. As there, all
   restricted f_i lie in <f_0, f_X, psi>, and W (x >= 5) is never killed. The Corollary should say this, or cite Lemma 5
   "applied to W1' = Q_1(W)".
5. **Lemma M, hypothesis (minor).** The proof uses (i): the column y_u is unique, so all pivots of F_(k+1) are <= s,
   that is, F_(k+1) is exhausted at s. "No alpha after s" does not exclude stages of order < k after s, which are also
   pivots of F_(k+1). State Lemma M with "F_(k+1) exhausted at s", as Section 0 does for (i) and (ii). The applications
   (Section 2, with every stage after s of order >= j + 2; H1, with F_(k+2) exhausted) satisfy this.
6. **Possible repairs (suggestions, not checked claims).**
   (a) *Lemma I':* for W1 = Q_1(W), b >= 2, x >= 2b - 1, no monomial: the closure stops at level 2 (S_3 = S_2), and
   S_2 != W1*. Then W cannot be killed, as in Theorem R (4). [M] For b = 2, 3, 4 this held in every space tested
   with x >= 2b - 1, at every good prime. That covers 23,833 (space, prime) pairs in the first six families, all of
   `backchain` (b <= 4), and all counterexamples to Lemma I. **For b = 5 it fails once** (`backchain`, k = 13,
   x = 9 = 2b - 1, chains (7,1,2), (3,3,2) plus two backward steps). Mod 41 and 53, the levels there are 4, 6, 7, 7,
   so level 3 occurs. The closure is still 7 < 14. Lemma I' is also false below the threshold: in the sharp examples,
   level 3 occurs. H1 needs only b <= 4.
   Note: the condition "S_2 cap G_c = L_c for all c" (step (2) of Theorem R) is not what holds. In exC, for example,
   l_2 + (c - 2)h lies in S_2 cap G_c for every c, but it creates no new functional.
   (b) *Model+:* Lemma I in model+ ("Lemma I+", `plus.py`, `run_plus.py`) held in all counterexamples of Correction 1
   (there W1 = V_(k+1), where model+ kills nothing, [G14B]). It also held in all 2,288 spaces with b = 2 or 3 and
   x >= 2b - 1 of `backchain` and `backsharp`, apart from one single-prime artifact. **It fails, however, for one b = 4
   space** (`ex/exF_k13_x7_b4_plus.txt`, x = 7, at all six primes tried: 37, 41, 43, 53, 59, 61; closure+ 5 of 11). So
   model+ alone does not rescue Lemma I for b = 4. A model+ version of Theorem R would need its own proof.

## Answers to the questions of the task

- **Is "x >= 2b - 1" the right threshold?** It is the threshold that H1 needs: a violation of H1 at b is exactly
  x >= 2b - 1, after the reduction to b' <= b (Step 0). It cannot be lowered: in the sharp examples (x = 2b - 2,
  killable) Lemma I must fail, and it does. I checked k = 8, chains (3,2,1), (7,2,1): sum dim N_c = 5 > x = 4. But no
  threshold of this kind makes Lemma I true. The family of Correction 1 has b = 3 and every x >= 5, and b = 4 fails up to
  x = 10 (`backsharp`). The obstruction is dim(W + tW) < x + b, not x.
- **Does the cap x <= 5 for kappa = 2 need Lemma I only for x >= 6?** As a reduction, yes. A state with b(s) = 3 that
  violates the cap has x >= 6, and b' is in {1, 2, 3}. b' = 1 is impossible (monomial). b' = 2 is [G10] Lemma 5, with
  Correction 4. b' = 3 needs Lemma I for b = 3, x >= 6. But that statement is false (k >= 8 in Correction 1; exD), so
  the weaker cap is not reduced to anything true either.

## 1. Lemma M and Theorem R, proved independently [P]

**Setting.** Let F_(k+1) be exhausted at s. For u in W1 = U_(k+1)(s) there is a unique column y_u of E_(k+1) with
polynomial u that vanishes on the stages <= s. Two such columns differ by an element of F_(k+1) that is zero up to s,
and that element is 0 because all pivots are <= s. For w in W, C y_w and y_(tw) both vanish up to s and have
polynomial tw, so C y_w = y_(tw). Put f_i(u) = (y_u)_i. Row i gives f_i((t - c_i)w) = 0 for all w in W.
U_(k+1)(i) = {u in W1 : f_j(u) = 0, s < j <= i}, and likewise U_k(i) = {w in W : f_j(w) = 0}. (A column of E_k vanishing
up to i is y_w by uniqueness.)

**Lemma M.** For a node c, the stages after s with node c that cut U_(k+1) have f_i in E_c = ((t - c)W)^perp (in W1*).
Their f_i are independent, because each cuts, so f_i is not in the span of the earlier ones. (t - c)W lies in W1
(Q_1(W) is in W1) and has dimension x, so dim E_c = b, and there are at most b such stages. The stages with node c that
cut U_k have restrictions f_i|W that are independent, and these lie in R(E_c). The kernel of R on E_c is
(W + (t - c)W)^perp = (W + tW)^perp, so dim R(E_c) = dim(W + tW) - x <= b. NOTES' proof is the same. The only point is
the hypothesis (Correction 5).

**Step 0 and Step 1.** The conditions on (f, g) see f only on JW and (t - c)W, and g only on W, JW and tW. So
S_r(W1) = res^(-1) S_r(Q_1(W)) for r >= 1, and killability depends only on Q_1(W). Level 1: g = 0, so S_1 = sum L_c.
For g in S_1 (which is in Lambda), g is in G_c iff g is in E_c, so S_1 cap G_c = L_c and S_2 = sum N_c. This agrees with
NOTES.

**Theorem R.** Assume Lemma I for (W, Q_1(W)). Let g be in S_2 cap G_c, and write g = sum h_(c') with h_(c') in N_(c'),
S h_(c') = R l_(c'), and l_(c') in L_(c'). Then
(S + T - cR) g = R sum_(c') [l_(c') + (c' - c) h_(c')] = 0. Each bracket is in N_(c'), so by Lemma I each bracket is 0.
For c' != c, h_(c') = l_(c')/(c - c') is in L_(c'). Then S h_(c') = 0 = R l_(c'), so l_(c') = 0 (R is injective on
L_(c')), and h_(c') = 0. For c' = c, l_c = 0, so h_c is in Lambda cap E_c = L_c. Hence S_2 cap G_c = L_c, every level-3
functional at c lies in N_c, and S_3 = S_2. Lemma I gives S_2 cap K = 0, and K != 0, so S_2 != W1*. NOTES' proof is the
same, with Theta in place of my l_(c'). It is correct.

**Lemma P** (read after my own work). Under H_J, W1 = W + JW, so f is determined by (Rf, Sf), K cap Lambda = 0, and
pi_2(Q) = W. The pairs y satisfy y o A = c y o B, and y -> y o B is injective. The eigenvector argument gives
directness. This is correct. It is consistent with the data: in exA, exC and exD (H_J holds) the sum of the N_c is
direct in W1*. In exB (H_J fails) it is not: the external sum has dimension 19, but its rank in W1* is 4.

## 2. Code and controls

- `lemi.py`: exact x, b = dim Q_1(W) - x, monomial test and H_J over Q (Fractions). Mod p: Lambda, L_c, N_c for all
  c in F_p, Lemma I (rank of R on the stacked N_c against sum dim N_c), and the full closure. A prime is used only if x
  and b mod p equal their values over Q.
- Controls reproduced: b = 2, k = 3, chain (3,2,0) is killable (closure 4/4). Sharp examples k = 6 (3,2,0),(7,2,0)
  and k = 8 (3,2,1),(7,2,1) have closure 7/7 with levels 3, 5, 7, and Lemma I fails there (5 vs 4). The NOTES artifact
  k = 8, (3,2,0),(7,2,1) has closure 8/8 mod 31 only (5/8 mod 37, 43). Model+ (`plus.py`): the k = 8 example stays
  killable (7/7). The k = 6 example has closure+ 1, and k = 4, (1,2,1) is killable, as in [G14B].
- `verify_exact.py` (sympy, independent of `lemi.py`): node polynomial = gcd of all b x b minors of the pencil, then L_c,
  N_c at its roots, and the kernel of R on the external direct sum. `certificate.py` prints explicit l, h and checks the
  identities exactly.
- Are the nodes rational? A test over F_p sees only nodes in F_p. `nodes_q.py` factors over Q the polynomial whose
  roots contain all nodes with L_c != 0. Over 361 spaces with x >= 2b - 1 (120 or 121 each from `backchain`, `backsharp`,
  `pointmix`) and 48 from `sparsepoly`, every factor is linear, so no node was missed. The `sparsepoly` run stopped at a
  space whose pencil is singular for every c (of the type of exB), where the polynomial is 0.

## 3. Families tested [M] (primes 41 and 53 unless stated; failures rechecked at all 19 primes 31-113)

Counts are spaces with b >= 2, x >= 2b - 1 and no monomial (the first number). "Nontrivial" counts the spaces with
sum dim N_c >= 2. Most random spaces have only the node 0, and they test Lemma I only weakly.

| family | what | spaces | nontrivial | robust Lemma I failures | killable |
|---|---|---|---|---|---|
| `sparse` | kernel of sparse integer functionals covering all coefficients | 3,351 | 0 | 0 | 0 |
| `sparsepoly` | span of sparse integer polynomials | 2,929 | 1,252 | 1 (exB, H_J fails) | 0 |
| `pointmix` | kernel of combinations of I_j(xi), j = -2..3, xi = -3..6 | 3,329 | 1,364 | 1 (exE) | 0 |
| `mono` | sparse spaces plus a monomial (Lemma I's statement has no monomial condition) | 3,317 | 206 | 0 | 0 |
| `backward` | random small space, then reversed level-1 stages (Jy, (t-c)y in Q_1(W)) or (t-c)y in Q_1(W) | 2,961 | 49 | 0 | 0 |
| `backsharp` | sharp and near-sharp chain spaces plus 1-3 backward steps | 1,681 | 430 | 260 (b = 4, 5) | 0 |
| `backchain` | random chain spaces (with coefficient rows) plus 1-2 backward steps | 5,152 | 3,974 | 642 (b = 3: 330, b = 4: 302, b = 5: 10) | 0 |
| `backkill` | backward search from killable small spaces (chains, x = 1, 2); keep the killable extensions (mod 41, 8,000 steps) | 3,942 (b = 2: 1,230; 3: 1,190; 4: 1,522) | - | 0 | 0 (but 1,457 killable spaces with x <= 2b - 2) |
| `climb` | local search maximizing sum dim N_c (mod 47; stopped early, about 20 min) | - | - | 7 (all robust: b = 3 at x = 5, 6, 6, 7; b = 4 at x = 7, 8, 9) | 0 |
| end profiles | W = U_k(s) at the start end of the record methods, orders 13-21, k = 6..10 [N] | 75 | 52 | 0 | - |

- No killable space with x >= 2b - 1 in any family, at any prime. Single-prime failures were rare, and none was
  killable at more than one prime.
- `mono`: Lemma I held in all spaces with a monomial. So the "no monomial" condition was not needed in these tests.
  The Corollary assumes it anyway.
- End profiles (`endspaces.py`, mpmath, 110 digits): E_k is built from the words w(A, C)e with polynomials w(J, t)1
  (requires 2k + 1 <= p). U_k(s) is formed for every s. Smallest singular value kept: 3.5e-13; largest treated as 0:
  1.3e-62. The 75 real states with x >= 2b - 1 have b = 2 (60), 3 (14), 4 (1), and Lemma I holds in all of them. I
  did not do the finish end. Its polynomial model has t replaced by 1 - t, so V_k does not carry over directly.
- Laplace family of `../../h1b/` (from the coordinator's description, my own generator `lap_own.py`): 1,043 spaces,
  including one backward step each. H_J fails in the pure Laplace spaces, and Lemma I holds in all of them.

## 4. Not checked

- NOTES Sections 2 and 3 (replays of checker B's relaxed-game states, the five kill paths, the 6,946 play states). I
  checked only that Lemma M, as proved, forbids paths that use one node more than b(s) times with each move cutting
  U_(j+1).
- The Lemma I+ failure (Correction 6(b)) is [M] only.

## 5. Files (this folder)

| file | purpose |
|---|---|
| `lemi.py` | exact invariants over Q; mod-p levels, Lemma I and closure |
| `run_fam.py` | families sparse, sparsepoly, pointmix, mono, backward, backsharp, backchain |
| `climb.py`, `backkill.py` | targeted searches (level-2 size; backward from killable spaces) |
| `verify_exact.py`, `certificate.py`, `gap02.py` | exact checks; certificate; the family of Correction 1 |
| `plus.py`, `run_plus.py` | model+ levels, Lemma I+ and closure+ |
| `endspaces.py` | spaces from the start ends of record methods [N] |
| `nodes_q.py`, `lap_own.py`, `cmp_author.py`, `t_known.py`, `t_istar.py` | rational nodes; Laplace family; author's `NL()`; controls; S_2 cap G_c |
| `ex/*.txt` | integer bases (rows = coefficients of t^1..t^(k+1)) of the examples |
| `logs/` | run logs (workstation runs copied here) |
| `run_ws.sh` | workstation launch (the later queues were written in the same way) |
