# Check B of `realization/h1_lemmaIprime/NOTES.md`

Date: 2026-12-11. Independent checker B (one AI agent). Not peer reviewed, not formalized.
Labels: [P] proved by hand (here: proof read line by line, or proved again); [X] exact computation over Q or Q-bar;
[M] modulo a prime; [Q] quoted (file and place given); [H] hypothesis.
NOTES = `../../h1_lemmaIprime/NOTES.md`; [H1N] = `../../h1/NOTES.md`; [CB] = `../h1_b/CHECK.md`;
[G10], [G14] = `../../growth10/NOTES.md`, `../../growth14/NOTES.md`.

Order of work. I wrote my own exact closure program first (`xclos.py`, no code from NOTES, [CB] or
`../growth14_a/`; only the input format of `../h1_b/ex/` is shared), with its own controls, and ran it on the
examples and on replicas of all seven family runs of NOTES. Then I proved Proposition 1 myself and compared, and
checked Section 4 line by line, re-deriving each step, with exact tests of Lemmas 2-5, 9 and Theorem 10. Then I
recomputed the stage bounds with my own driver of `count13.make` / `bounds13`.

## Verdict

**Holds with corrections.** The corrections are minor (wording and one missing hypothesis in a reduction
statement); no proved statement fails and no number changes.

- Claim 1 (Lemma I' exact on [CB]'s examples and on the family samples) is reproduced exactly with my own code
  [X]: the levels of all 12 examples, the 5 controls, and all 2,314 family spaces agree with NOTES space by
  space (same generator calls, same order). New exact samples (my own family with algebraic nodes, and a b <= 5
  run at k = 12..14) add no counterexample for b <= 4 [X]. **The b = 5 failure of Lemma I' is now exact [X]**:
  three spaces with x = 9, b = 5 have levels 4, 6, 7 / 3, 6, 7 / 4, 6, 7 over Q-bar (closure 7 < 14), also modulo
  41 and 53.
- Claim 2 (Proposition 1) is correct [P]. My own proof is the same argument (Section 3 below).
- Claim 3 (Theorem 11: killable, no monomial, gap b => x <= b(b-1)) is correct [P], with Lemmas 2, 3, 4, 5, 9,
  Theorems 6, 10 and Corollary 12 (a). Exact tests of Lemmas 2, 3-5, 9 and Theorem 10 on 16 killable examples
  (11 of them my own) and on 172 random states (344 stage sequences, 36 of them with a first block of length
  2b - 1, all closed as the proof predicts), with negative controls, show no violation [X].
- Claim 4 (Lemma 7 and the stage patterns of Corollary 12 (c)) is correct [P].
- Claim 5 (conditional stage bounds) is reproduced exactly by my own driver [X]: N(3,2) = 20, N(3,3) = 27,
  N(4,2) = 34, 37 orders improved, total gain 73, with the same list of orders and values; the cap for kappa = 2
  alone gives 36 orders and 69. These bounds are conditional only on Theorem 11 (and Corollary 12 (a)), which this
  check finds correct; a second check (check A) is still needed before they are used.

**Corrections**

1. (Section 1, last paragraph; minor) "H1m(b) implies H1 for kappa = b - 1 in tableaux" needs H1m(b') for all
   2 <= b' <= b: a tableau state with b(s) = b passes, by Step 0, to (W, Q_1(W)) with a gap b' <= b, and
   x >= 2b - 1 >= 2b' - 1. For kappa = 2 this is H1m(2) (Theorem 6) and H1m(3), so nothing changes in the use made
   of it; for kappa = 3 it needs H1m(3) and H1m(4).
2. (Section 6, first item, and Status 2; minor) For singular pencils the missing statement is that W is not
   killable, i.e. S_3 = S_2 **and S_2 != W1\***; "S_3 = S_2" alone does not exclude a kill (it only gives
   S_infinity = S_2). Lemma I' as stated in Section 1 has both parts, so the reduction in Status 2 is right as
   long as "the singular case" means Lemma I' for singular pencils.
3. (Section 2, "Limits"; minor, the statement is stronger than written) The treatment of special nodes is not
   probabilistic: every rank-dropping c is a root of every r x r minor of M(c), hence (Cauchy-Binet) of
   det(P M(c) Q) for every P, Q, so a nonzero random determinant can only add roots, never lose one. For the generic
   part, r + 1 distinct points of any kind suffice (r = generic rank), because M(c) v(c) = 0 holds identically for
   the Cramer kernel vectors v(c) (degree <= r), whose coefficient vectors span the generic part. I did not
   read `exact_levels.py`; the agreement on all 2,331 spaces suggests it does this correctly.
4. (Section 4, test of Lemmas 3-5; remark, not an error) The pairs (lam, r) = (3, 1) for `sharp6`, `sharp8` and
   (4, 2) for `sharp12` belong to one stage basis. Other valid orderings give (2, 2) for b = 3 and (3, 3) for
   b = 4 (`logs/seq_own_kills.log`); n = lam + r = 2b - 2 in every case, as Theorem 10 requires.

## 1. Own exact closure (`xclos.py`) and controls

**Method.** W1 = Q_1(W) with an RREF basis; functionals are coordinate vectors in the dual basis; R, S, T are
x by (x + b) rational matrices. A level step with history space S_r (rational basis, dimension s) solves
M(c) z = 0 for z = (phi, y), g = y . basis(S_r), with M(c) = M0 - c M1 (3x rows):
(T - cR) phi = 0, S phi - R g = 0, (S + T - cR) g = 0. S_(r+1) = S_r + the phi-parts of ker M(c) over all
c in Q-bar. S_r is Galois-stable, so it has a rational basis, and it is computed exactly:
- *special nodes*: every c with rank M(c) < r (r = generic rank) is a root of every r x r minor, hence of
  det(P M(c) Q) for any integer P (r x 3x), Q ((x+b+s) x r) (Cauchy-Binet). D = gcd of two such determinants
  (each nonzero; computed by exact evaluation at r + 1 points and interpolation). For each irreducible factor F of
  D over Q, the kernel of M(theta) is computed over the field Q[c]/(F) (own arithmetic), and each kernel vector
  v = sum theta^j u_j contributes the rational vectors u_j; their Q-bar span is the sum of the kernels at the
  conjugate roots (Vandermonde). Spurious roots of D only add vectors that are valid anyway.
- *generic part*: kernels at 2r + 2 distinct rational points (r + 1 would do, see Correction 3).
Nothing is probabilistic: a zero determinant is redrawn (six tries, then the program stops; it never stopped).
`pclos.py` is an independent mod-p closure over all c in F_p (numpy), used for the [M] cross-checks.

**Controls** [X]:
- Killable controls of NOTES: `ctrl3`, `ctrl4` levels 2, 3, 4 of 4; `sharp6`, `sharp8` 3, 5, 7 of 7; `sharp12`
  4, 7, 10 of 10 (`logs/ex_exact.log`). The nodes found agree with the mod-41 and mod-53 runs of `pclos.py`
  (`logs/ex_mod41_53.log`).
- **Algebraic nodes** (`ctrl_alg.py`, `logs/ctrl_alg.log`): sharp-type chain spaces with the chains at the conjugate
  roots of c^2 - 2, c^2 - c - 1 (b = 3, x = 4, k = 6 and 8) and c^3 - 3c - 1 (b = 4, x = 6, k = 9), built over Q.
  The program finds the factors of degree 2 and 3 and full closures (levels 3, 5, 7 and 4, 7, 10), as in the
  rational sharp examples. Modulo 41 such nodes are invisible when F has no root in F_41 (seen in my family
  `algchain`, Section 2: exact levels [3], mod 41 [1]). So the exact code does handle algebraic nodes.
- 11 own killable examples with x = 2b - 2 (and one with x = 3, b = 3) at new rational nodes (`own_kills.py`,
  `ex_own/`, `logs/own_kills.log`): all have full exact closures.

## 2. Claim 1: Lemma I' exact

**Examples of [CB]** [X] (`logs/ex_exact.log`): same levels, closures and ranks on W as the table of NOTES
Section 2 for all 12 spaces (exA 3, 5; exB 3, 4; exC 3, 4; exD 3, 4; exE 4, 6; exF 3, 5; the six gap spaces 3, 4).
Lemma I' holds exactly in all 12. Condition (H), tested exactly through Proposition 1 (i) (S_2 cap K in H): holds
in exA, exC, exD, exE, exF and the gap spaces; fails in exB (singular pencil; my program finds a generic L_c) and
in the five killable controls, as NOTES says (there [M]; here [X]).

**Replicas of the seven family runs** [X] (`fam_x.py`, same generator calls as NOTES' `fam_exact.py`, so the same
spaces in the same order; logs `logs/fx_*_s11/s41/s12/s42/s13/s14/s15.log`; comparison `compare_logs.py`,
summary `summarize.py`, `logs/summary.log`). For all 2,314 spaces, k, x, b, H_J, dim(W + tW) - x, the exact level
dimensions and the rank on W agree with NOTES' logs line by line (0 mismatches). Totals: b = 2: 1,066 spaces (123
with a second level), b = 3: 930 (223), b = 4: 297 (170), b = 5: 21 (10); no space has more than two levels, none is
killed. These are exactly the totals of NOTES' table. In addition, (H) holds exactly in all 2,314 spaces
(no singular pencil occurs in these samples), and S_2 cap K != 0 (but inside H) in 210 of them.

**New exact samples** [X]:
- `backchain`, k = 12..14, seed 101, b <= 5 (`logs/fx_backchain_s101_b5.log`; stopped by me after 272 spaces):
  b = 2: 118, b = 3: 102 (45 with a second level), b = 4: 47 (33), b = 5: 5 (3). No space with b <= 4 has a
  third level or is killed, and (H) holds in all of them. One b = 5 space (x = 9) has levels 3, 6, 7 and fails (H):
  a fourth instance of the b = 5 failure, found without aiming for it.
- own family `algchain` (chains at the two roots of a random irreducible quadratic, optionally a rational chain and
  coefficient rows, then 0-2 backward steps of [CB]'s kind; `logs/fx_algchain_s71.log`): 601 spaces (b = 2: 100,
  b = 3: 395, b = 4: 106); 374 of them have an algebraic node (a quadratic factor; 117 of these have a second level).
  None has a third level or is killed, and (H) holds in all. In 203 of them the levels modulo 41 are smaller than
  the exact ones (nodes not in F_41; 2 more are larger, bad reductions), which is why the exact treatment matters here.

**The b = 5 failure** (`b5_search.py`, `logs/b5_search_s1.log`): the three chain paths of [CB] and NOTES (chains
(7,1,2),(3,3,2) then B7, B3; (1,2,1),(4,1,2), r1, then B0, B4; (5,1,2),(3,-1,2) then B2, B5; k = 13, backward steps
with random y). The first space of each path with x = 9, b = 5 has levels 4, 6, 7 / 3, 6, 7 / 4, 6, 7 modulo 41
and modulo 53, and the **same levels exactly over Q-bar** [X], closure 7 < 14, (H) false. So Lemma I' fails for
b = 5 exactly (NOTES and [CB] had this modulo primes). The bases are in the log.

**Mod-41 artifacts** (side remark): in 21 of the 2,589 spaces of [CB]'s families run here, the levels modulo 41 are
larger than the exact ones (e.g. exact [1], mod 41 [2, 3]); rerunning seven of them modulo 43, 47, ..., 71 gives the exact
levels at every other prime (`replay_p.py`, `logs/replay_p_backsharp_s42.log`), so they are bad reductions at 41.
In `algchain` the mod-41 levels are smaller in 203 of 601 spaces (algebraic nodes not in F_41). NOTES' Section 3 counts are at
the single prime 41, so a few of its entries may be artifacts of this kind; they are evidence only and are not
used in any proof.

## 3. Claim 2: Proposition 1

**My proof** (written before comparing). (i) If (H) holds and kappa = sum beta_xi in S_2 cap K, then
sum R beta_xi = 0, so R beta_xi = 0, beta_xi in E_xi cap K = (W + (t - xi)W)^perp = (W + tW)^perp = H, and kappa
is in H. Conversely, let S_2 cap K lie in H, and sum beta_xi vanish on W. Put kappa_j = sum xi^j beta_xi
(in S_2). Since T beta_xi = xi R beta_xi, R kappa_(j+1) = T kappa_j. kappa_0 is in S_2 cap K, hence in H, so
T kappa_0 = 0 and kappa_1 is in S_2 cap K; inductively R kappa_j = 0 for all j, and Vandermonde gives every
R beta_xi = 0.
(ii) Let f be a stage functional at c with history g in S_2 cap G_c, g = sum h_xi (h_xi in N_xi, S h_xi = R l_xi,
l_xi in L_xi; add xi = c with zeros if needed). Then 0 = (S + T - cR) g = R sum (l_xi + (xi - c) h_xi), and each
bracket is in N_xi, so by (H) R l_c = 0, hence l_c = 0 (R is injective on L_c: an element of L_c cap K kills W, JW
and (t - c)W, hence W1) and h_c is in Lambda cap E_c = L_c; and for xi != c, R h_xi = -R l_xi / (xi - c).
For xi != c put u_xi = -h_xi/(xi - c) - l_xi/(xi - c)^2, an element of S_2. Then
(T - cR) u_xi = -R h_xi - R l_xi/(xi - c) = 0 and S u_xi = -R l_xi/(xi - c) = R h_xi. So f - sum_(xi != c) u_xi
is in E_c with S(f - sum u_xi) = R g - sum_(xi != c) R h_xi = R h_c, which is in R(L_c): it lies in N_c. So f is in
S_2, S_3 = S_2 = S_infinity. If S_2 = W1\*, then K is in H by (i), so W + tW = W, impossible for W != 0. QED [P]

**Comparison.** NOTES' proof is the same; its phi is my f - sum u_xi. Every line checks. The equivalence with
"every functional of S_2 vanishing on W vanishes on tW" is (i). (H) is implied by Lemma I (which asks R to be
injective on the external sum of the N_c). The remark that (H) fails for singular pencils is right: R is injective
on each L_c, so infinitely many nonzero R(L_c) cannot be independent in W\*. Proposition 1 holds over any field
(nodes in the field), with distinct nodes only for Vandermonde.

The exact data agree [X]: in no space of Sections 1-2 do (H) and a third level occur together; all killable
controls fail (H).

## 4. Claim 3: Theorem 11 and the lemmas it uses

I read the statements, derived each step myself, and then compared with NOTES line by line. Notation as in NOTES
Section 1 (Lambda = (JW)^perp, K = W^perp, H = (W + tW)^perp, E_c, G_c, L_c, N_c; f_0 = coefficient of t^o, o the
lowest order in W; "gap" b = dim Q_1(W) - x).

- **(F0), (F1)** [P]: correct (W + JW + tW = W1; W + (t - c)W = W + tW).
- **Lemma 2 (i)** [P], correct, using "no monomial" for c = 0 (the section's standing assumption). dim L_c = b
  forces JW = (t - c)W, so w -> ((t - c)w)' maps W into itself; its eigenvectors (t - c)^j have distinct eigenvalues
  j + 1, so W is spanned by powers of (t - c): impossible for c != 0 (they do not vanish at 0), monomials for c = 0.
- **Lemma 2 (ii)** [P], correct (needs x >= 2 and no monomial): G = {w : Jw in tW} has dimension x - 1, lies in
  ker f_0, hence equals the elements of order > o, and is invariant under w -> (Jw)/t, which is diagonal on
  monomials with distinct eigenvalues 1/(j + 1); so W would contain a monomial.
- **Lemma 3** [P], correct. With a level-by-level basis of stage functionals, R a = S and R gamma = T hold on the
  basis and hence everywhere; R Z f_i = (S + T - c_i R) g_i = 0. The converse also holds (a basis with these
  properties consists of stage functionals whose histories lie in earlier spans, so it lies in S_infinity).
  Remark: Theorems 10 and 11 use only these properties, so they apply to any such ordering, e.g. the order of the
  stages of a tableau (restricted to the stages that cut U_(k+1)).
- **Lemma 4** [P], correct. The eigenbasis adapted to the flag P cap M_i exists because gamma is diagonalizable and
  preserves the flag; the recursion (d_j - d_l) al_(jl) = sum_(l<i<j) al_(ji) al_(il) and the induction on j - l give
  al_(jl) = 0 unless d_j = d_l, and (a^2)_(jl) = 0. Then f in P_c has T f = c R f, a f in P_c, S(a f) = R a^2 f = 0,
  so a f is in L_c and f in N_c.
- **Lemma 5** [P], correct: Z(M_i) lies in M_i cap K = 0; ker(a on M_i) = M_i cap Lambda; im a is in ker a; R is
  injective on M_i cap Lambda, and dim R(Lambda) = b - dim(Lambda cap K) = dim(W + JW) - x.
- **Theorem 6** [P], correct (the proof of [G10] Lemma 5 in the model). Down stages before W is killed give
  dim Q_1(W(i)) = dim W(i) + 1 and a monomial by [G10] (Q4) [Q]; Q_1(W(i)) is in W1(i) because f_l(tw) = c_l f_l(w)
  and f_l(Jw) = (a f_l)(w) with a f_l in M_(l-1). The case analysis of stage 4 covers c_4 not in {0, X} (L_(c_4) = 0,
  so g = 0).
- **Lemma 7** [P], correct (Section 5).
- **Lemma 9** [P], correct, and the key new step. e = (o + 1) e_(o+1) has S e = R f_0, T e = (o + 1) R f_0;
  chi = f - e is in Lambda; writing chi as a sum of chi_c in L_c (allowed by the hypothesis), injectivity of R on
  Lambda gives sum c chi_c + (o + 1) f_0 = 0; the sum of the L_c is direct (apply T repeatedly, Vandermonde), and the
  component in L_0 is (o + 1) f_0 = 0, false in characteristic 0. (Over F_p the argument fails when p divides o + 1;
  not relevant here.)
- **Theorem 10** [P], correct. From n >= 2b - 1 and Lemma 5: lam = b, so Lambda is in M_n, R is injective on Lambda,
  and Lambda (= ker a on M_n, gamma-invariant) is spanned by gamma-eigenvectors, which lie in the L_c; Lemma 9
  applies. gamma f_0 = 0; f_0 in a(M_n) would give u_0 in (M_n)_0, which is in E_0, with S u_0 = R f_0; so r = b - 1,
  n = 2b - 1. Stage n + 1 exists because n <= x < x + b. Its history g lies in L_c (components: a + (xi - c) is
  invertible for xi != c since a^2 = 0), g is not in a(M_n) (else f_(n+1) would be in M_n), so f_0 = a u + al g with
  al != 0; c != 0 contradicts the previous step via the 0-component, and c = 0 gives f' = al f_(n+1) + u_0 in E_0
  with S f' = R f_0. All steps check.
  The proof shows a little more, for any W (killable or not): if a sequence with Lemma 3's properties has R injective
  on M_n with n >= 2b - 1, then n = 2b - 1 and every stage functional with history in M_n lies in M_n. This is
  what I tested on non-killable states.
- **Theorem 11** [P], correct. With n maximal (R injective on M_n), n <= 2b - 2; if n < x, stage n + 1 is a down
  stage, (W(n), W1(n+1)) is killed by the restrictions of the later f_j (they are stage functionals for it, with
  histories in the earlier spans, and span W1(n+1)\*), so by [H1N] Step 0 [Q] (W(n), Q_1(W(n))) is killable with a
  gap b'' between 2 (no monomial, (Q4)) and b - 1. Induction: x <= 2b - 2 + (b - 1)(b - 2) = b(b - 1); for b = 2 no
  down stage is possible, x = n <= 2.
  (I checked Step 0 again: the conditions involve f only on JW and (t - c)W and g only on W, JW, tW, so
  S_r(W1) = res^(-1) S_r(Q_1(W)) for r >= 1.)
- **Corollary 12 (a)** [P], correct: the f_i of the later stages satisfy (a)-(c) of [G14] 3.1 [Q] and span W1\*, so W
  is killable in the model with W1 = U_(k+1)(s), which contains Q_1(W); Step 0 and Theorem 11 give
  x <= b'(b' - 1) <= b(s)(b(s) - 1). (b), (c): Section 5.

**Exact tests** [X] (`seq_tests.py`, `lemma_fam.py`). A *stage sequence* is built greedily over Q: at each step the
candidate nodes are the rational roots of the special polynomial of the one-step system with history space M (plus
two random rational nodes), and a random stage functional not in M is appended ("prefer" keeps R injective while
possible). For each sequence the program checks (K1)-(K3), Z = 0, a^2 = 0 and a gamma = gamma a on the first block
M_n, n = lam + r (Lemma 5), and Theorem 10 in the form above (n <= 2b - 2, or n = 2b - 1 and no stage functional
outside M_n at any node of Q-bar, computed with `xclos.step`); for a sequence that spans W1\* (a kill) n <= 2b - 2.
- Killable examples (`logs/seq_own_kills.log`): ctrl3, ctrl4, sharp6, sharp8, sharp12 and my 11 own kills
  (b = 2, 3, 4), three random kill sequences each: all checks hold; n = 2b - 2 (= x) in every kill (n = 3 = x for
  the own k = 7 example with x = 3, b = 3). (lam, r) varies with the ordering: (3, 1) and (2, 2) for b = 3,
  (4, 2) and (3, 3) for b = 4. Lemma 9's hypotheses hold in all 16 and no f in E_0 with S f = R f_0 exists.
- Negative control ("nohist": the condition g in G_c dropped): (K3) fails in sharp6 and the k = 9 own example,
  and on random states blocks longer than 2b - 2 appear (below), so the test can see a violation.
- Lemma 9 negative control: exF of [CB] violates the hypotheses (dim S_1 = 3 < b = 4) and does have such an f.
- Random states (`lemma_fam.py`; `logs/lf_backchain_s201.log`, `logs/lf_backsharp_s203.log`, both stopped by me
  after 135 and 39 spaces; counts `logs/lf_summary.log`): 172 spaces with no monomial, b >= 2, x >= 2 (all x), two
  sequences each (344 sequences). No violation of anything tested:
  - Lemma 2 (i): dim L_c <= b - 1 at every special node, algebraic ones included (the generic dimension of L_c in
    the 18 singular-pencil spaces is not logged, so for those the test covers only special nodes).
  - Lemma 2 (ii): 61 spaces with dim L_0 = b - 1, no f in E_0 with S f = R f_0 in any.
  - Lemma 9: 104 spaces satisfy its hypotheses, no such f in any. Negative control: among the 53 spaces satisfying
    neither hypothesis, such an f exists in 26, so the test can fail.
  - Sequences: (K1)-(K3), Z = 0, a^2 = 0, a gamma = gamma a and n = lam + r hold in all 344; 62 of them are kills
    (31 killable states, all with x <= 2b - 2: (x, b) from (2, 2) to (5, 4)), all with n <= 2b - 2. The first block reaches n = 2b - 1 in 36 sequences of
    non-killable states (largest n: 3, 5, 7 for b = 2, 3, 4), and in **all 36** no stage functional at any node lies
    outside M_n, as the proof of Theorem 10 predicts. n > 2b - 1 never occurs.
  - Negative control "nohist": (K3) fails in 86 of 172 sequences, and the first block exceeds 2b - 2 in 30 (it can,
    since without the G_c condition nothing forbids it).

## 5. Claim 4: Lemma 7 and the stage patterns

**Lemma 7** [P], correct. Each stage lowers dim W1(i) by 1 and dim W(i) by 1 (new) or 0 (down), so before the
first down stage dim W1(i) - dim W(i) = b. If the first down stage came at dim W(i) >= 2b - 1, the state after it is
killable (restriction argument of Theorem 11) with gap 2 <= b_i <= b - 1 and dim W(i) >= 2b - 1 > 2 b_i - 2,
against H1m(b_i). So the first x - (2b - 1) stages are new (even x - (2b - 2)), and at i = x - (2b - 1) the state has
dim W(i) = 2b - 1 and gap b_i <= b; b_i < b is excluded in the same way, so b_i = b and W1(i) = Q_1(W(i)).
**Corollary 12 (b)** follows with H1m(2) = Theorem 6.

**Patterns of Corollary 12 (c)** [P], correct. b = 3, x in {5, 6}, killable. Let n be maximal with R injective
on M_n; n <= 4 (Theorem 10). If n = x then x <= 4, so n < x and stage n + 1 is a down stage; after it the gap is
dim W1(n+1) - dim W(n) = 2, and since Q_1(W(n)) is inside W1(n+1) with gap >= 2 (no monomial), W1(n+1) = Q_1(W(n)).
A second down stage before W is killed would give gap 1 and a monomial, so all later stages that cut W are new, and
Theorem 6 gives dim W(n) <= 2. Hence x = n + dim W(n) with n <= 4, dim W(n) <= 2: x = 5 gives (n, dim W(n)) = (4, 1)
or (3, 2), x = 6 gives (4, 2), i.e. exactly the three forms stated ("4 new, down, 1 new", "3 new, down, 2 new",
"4 new, down, 2 new"; the stages after W is killed are not counted). "Five new stages first" is excluded by
Theorem 10. The functional of S_2 vanishing on W but not on tW exists by Proposition 1 (killable implies not (H),
and (i)).

## 6. Claim 5: the conditional stage bounds

Own driver `bounds_caps.py` (uses only `count13.make`, `bounds13.mk_ok/fwd/bwd/bound` and `count10.N1/N2`, not
`growth14/gains.py` or NOTES' `gains_caps.py`): N(g, h) = min(count13 with all checked rules and the caps,
N1, N2) for g + h <= 12, then both minimizations of `bounds13` (forward and backward; they agree), never below
`figures/lower_bounds.txt`. Reading of the caps: `caps={(kappa, True): c}` bounds the new stages still to come at a
state with that kappa and no alpha, no beta later; at such a state each later new stage lowers x by one and x ends at
0, so this is a bound on x(s), which is what Corollary 12 (a) gives (c = kappa(kappa + 1)). Log `logs/bounds_caps.log`
(4.3 min on the laptop).

| caps | N(3,2) | N(3,3) | N(3,4) | N(4,2) | N(4,3) | N(5,2) | orders improved | sum of gains |
|---|---|---|---|---|---|---|---|---|
| none (control: reproduces `figures/lower_bounds.txt` at all orders 18-100) | 21 | 28 | 35 | 36 | 46 | 55 | 0 | 0 |
| kappa = 2: 6 | 20 | 27 | 34 | 35 | 45 | 54 | 36 | 69 |
| kappa = 3: 12 alone | 21 | 27 | 34 | 34 | 44 | 53 | 34 | 69 |
| kappa = 2: 6 and kappa = 3: 12 | 20 | 27 | 34 | 34 | 44 | 53 | 37 | 73 |
| kappa (kappa + 1) for kappa = 2..11 | 20 | 27 | 34 | 34 | 44 | 52 | 37 | 73 |

The list of improved orders and values for the caps 6 and 12 (46: 127 -> 128, ..., 100: 349 -> 351) is identical to
the one in NOTES Section 5 [X]. The worst sequences (trace) show the mechanism: without caps a kappa = 2 state with no
alpha and no beta later is allowed 5 new + down + 2 = 7, and a kappa = 3 state 7 + down + 5 + down + 2 = 14 in effect;
the caps replace these by 6 and 12.
These bounds are conditional on Theorem 11 / Corollary 12 (a), which I find correct; NOTES asks for an independent
check before they enter `figures/lower_bounds.txt`, and this is one of the two.

## 7. Not checked

- NOTES Section 3's [M] counts of (H) (`hom.py` logs, 3,402 spaces at prime 41) and Lemma 2 / Lemma 9 counts
  (`check_facts.py`, `test_f0.py`) were not rerun as such; my exact tests of the same statements on other samples are
  in Sections 2 and 4. NOTES' programs were not read, except the generation loop of `fam_exact.py` (to replicate the
  samples) and `gains_caps.py` (to see which caps it sets).
- The [Q] inputs: [G10] (Q4) (from [S2] Lemma 2), [G14] 3.1 (model and no monomial), [H1N] Step 0 (which I
  re-derived), [G13]/[G14] count code (used as is; its control reproduces the stored table).
- The suggestions of NOTES Section 6 (not claims), except the identities of its second and fourth items, which are
  correct [P] (T e_j = R e_(j-1), S e_j = R e_(j-1)/j; relations over n nodes vanish on the t-chains of length n).

## 8. Files (this folder) and reproduction

| file | purpose |
|---|---|
| `xclos.py` | own exact closure over Q-bar (all nodes, algebraic ones via Q[c]/(F)); `python3 -B xclos.py SEED FILES` |
| `pclos.py`, `t_pclos.py` | own closure modulo p, all c in F_p |
| `ctrl_alg.py` | positive controls with algebraic nodes |
| `own_kills.py`, `ex_own/` | own killable examples (x = 2b - 2) |
| `fam_x.py` | exact levels on [CB]'s families (replicas of NOTES' runs) and the own family `algchain` |
| `compare_logs.py`, `summarize.py` | line-by-line comparison with NOTES' logs; counts |
| `replay_p.py` | recheck of mod-41 discrepancies at other primes |
| `b5_search.py` | b = 5 failure, mod 41, 53 and exact |
| `seq_tests.py`, `lemma_fam.py`, `s2rank.py` | tests of Lemmas 2-5, 9, Theorem 10 (stage sequences) |
| `bounds_caps.py` | conditional stage bounds (own driver of count13 / bounds13) |
| `run_ws.sh`, `run_ws2.sh` | workstation launches (cores 33, 34; 16 GB cap; PIDs in the workstation folder) |
| `logs/` | all logs (workstation logs copied here) |

The programs import `../h1_b/run_fam.py` and `lemi.py` (generators of the families only), and the count code of
`../../growth13`, `../../growth10`. Compute: laptop runs under one minute each except `bounds_caps.py` (4.3 min, one
thread, < 200 MB); workstation cores 33 and 34, one single-threaded process each, memory cap 16 GB (`ulimit -v`),
peak resident memory about 100 MB. The replica runs took 2-15 minutes each; the b <= 5 run (seed 101) and
the two `lemma_fam` runs were stopped by their recorded PIDs once enough data were in (their logs hold every space
finished). No job of mine is running; cores 33 and 34 are free.
No Runge-Kutta method was computed, so there is no `methods/` folder.
