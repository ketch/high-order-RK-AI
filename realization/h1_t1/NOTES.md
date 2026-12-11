# T1(3): a first block of 4 followed by a down stage (b = 3)

**Status: Checked twice (checks/h1_next_t1_a, checks/h1_next_t1_b): holds with corrections; corrections applied
2026-12-11.**

Date: 2026-12-11. One AI agent. Not peer reviewed, not formalized.
Labels: [P] proved here by hand, [X] exact computation over Q, [M] modulo a prime, [N] numerical,
[H] hypothesis, [Q] quoted. [HN] = `../h1_next/NOTES.md`, [IP] = `../h1_lemmaIprime/NOTES.md` (checked twice),
[CB] = `../checks/h1_lemmaIprime_b/CHECK.md`. Notation of [HN] Section 1 and [IP] Section 1.
Check A, check B = `../checks/h1_next_t1_a/CHECK.md`, `../checks/h1_next_t1_b/CHECK.md` (the two checks of this note
and [HN]); "A HT-1", "B T1-1" etc. name their correction items.

## Summary

1. **T1(3) as stated in [HN] (a local statement) is false, for x' = 1 and for x' = 2** [X]. Exact
   counterexamples over Q: spaces W with b = 3, no monomial, x = 6 (resp. 5), with a first block of four new
   stages (R injective) followed by a down stage, and W(4) = U of dimension 2 (resp. 1). Example
   (`ex/cc_2_8.json`, x = 6): U = <w, g>, w = t^2 - 14t^3 + 70t^4 - 168t^5 + 210t^6 - 132t^7 + 33t^8,
   g = tw' - 2w, W = U + <w', g'> + <g'' + 42 w', s2>, s2 = q/(t - 3) for some q in Q_1(U) with q(3) = 0;
   nodes 0, 1, 1, 3, then 3 (down). Verified exactly (`verify_exact.py`) and modulo 101, 1009 with independent
   code (`verify_block.py`, which uses check A's closure-model code `core.py`); negative control rejected.
   Both checks reproduced the counterexamples exactly over Q with their own code (check A Section 3.1, check B
   Section 2).
   [HN]'s data did not contain such a block. The first version explained this by "a block of this kind needs W to
   contain DQ_1(U) (Lemma B), which random spaces of the families never do"; **this explanation is wrong for the
   chain family** (A HT-1; see Section 5): there the obstruction is dim S_2 = 4 < 5 [X, check A].
2. **None of these spaces is killable** [X]: in the two families tested exactly (r = 2..6, d up to 12, six nodes
   lambda, three choices of q; `logs/sweep_*.log`), the exact closure over Q-bar with all nodes (check B's earlier
   `xclos.py`) stops at S_2 = P (dimension 5) in all 305 records with x = 6 and all 360 with x = 5. These are
   102 and 120 distinct spaces, since the three choices of q give the same space (B T1-1; Section 4); nine
   further records ended with an error in the generator (Section 4). Condition (H)
   of [IP] was not computed in the sweep (A HT-2); it holds exactly in the five examples checked one by one
   (Section 4, and check A Section 3.1). So **the form of T1(3) that the cap needs, "in a kill" (T1k(3) below), is
   not refuted**, but no proof can be local: it must use the later stages.
3. **Reformulation and structure** [P] (Sections 2-4): the configuration is equivalent to commuting maps A, C
   on the 5-dimensional quotient V = W1/Q_1(U) (Proposition R); exactly two eigenvalues of C carry A; for
   x' = 2 a normal form (X1) of U when DQ/U is spanned by derivatives; in X1 the hyperplane H0 = W/U is
   C-invariant (Proposition X1).
4. **Reduction of T1k(3)** [P] (Lemma K, Section 6): if H0 is C-invariant (equivalently the element kappa
   spanning P cap K vanishes on tW) and S_2 = P, then no stage at all can follow the down stage: every stage
   functional with history in M_5 lies in M_5 (B T1-4). A kill needs m = x + 3 >= 8 stages, so W is not killable.
   Hence T1k(3) follows from (R1) "H0 is C-invariant" and (R2) "S_2 = P" in every configuration.
   (R1) is proved for x' = 2 in normal form X1; (R2) is open; both hold in all examples [X], and in all 600
   distinct configurations of check B's own implementation of the two families of Section 4 [X, check B
   Section 3.1].
5. **What is not done**: T1k(3) is not proved, so the cap x <= 5 for kappa = 2 is **not** proved and no
   stage bound changes (the conditional table of [HN] Section 5 stays conditional). Open: (R2); (R1) for
   x' = 2 outside X1 (case X2: some derivative of an element of U lies in U) and for x' = 1 (all of it except the
   constructed family of case K2, Section 4).
6. Numerical searches (`numsearch*.py`) are **not evidence**: they did not find the exact solutions of item 1
   at d = 8 (they drift to non-diagonalizable limits). They did show that without "C diagonalizable" (Jordan
   blocks allowed) solutions are plentiful [N], so diagonalizability (stage functionals are eigenvectors
   of gamma) is essential to every argument.

## 0. Which case matters for which bound [P, from [IP] Thm 10, 11, Thm 6]

In a kill with b = 3 and an early down stage, x = n + x' with n <= 4 and x' <= 2. So x = 6 occurs only as
(n, x') = (4, 2): **the cap x <= 5 needs only T1k(3) for x' = 2.** The case x' = 1 ("4 new, down, 1 new",
x = 5) matters only for H1 (x <= 4), together with T2.

## 1. Re-verification of [HN] Lemmas A, B

Lemma A (i)-(iii) and Lemma B (Lambda in P, Q := Q_1(U) in JW, DQ in W, rank(a|P) = 2) re-derived line by
line; no error found [P]. Also used: W cap Q = U (R(P) = R(M_4) has dimension 4 = codimension of U in W, and
R(P) is the annihilator of W cap Q) [P]; deg U = deg W (Lemma A (iii)). Subcase statements of Lemma B (I)
were checked as far as used (ord U = o + 1 in subcase (I)). Lemma C and Proposition 1 were not needed.
This note applies Lemmas A and B to spaces that are not killable (the configurations of Section 4). This is valid
(A HT-3, A HN-4): although [HN] Section 4 first said "Throughout: W killable", the proofs of Lemmas A and B use only
the stage functionals f_1, ..., f_5 (with (K1)-(K3) on their span) and [IP] Lemmas 4, 5, 9 and (F0), none of which
needs a kill. [HN] now states this.

## 2. Reformulation in V = W1/Q [P]

V = W1/Q has dimension 5; H0 := image of W = W/U is a hyperplane (W cap Q = U); iota, Jbar, tbar: W/U -> V
are induced by inclusion, J, t (JU, tU lie in Q). P = Q^perp = V^*.

**Proposition R.** A first block f_1..f_4 (R injective on M_4) followed by a down stage f_5 with W(4) = U
exists iff there are linear maps A, C on V and v in V \ H0 with A iota = Jbar, C iota = tbar, A^2 = 0,
AC = CA, C diagonalizable, A v = 0, C v = lam v.
*Proof.* (=>) A, C are the transposes of a, gamma on P = M_5 (Lemma A: Z = 0 on P, so [IP] Lemma 4 gives
a^2 = 0, a gamma = gamma a, gamma diagonalizable); (p, A iota w) = (a p)(w) = (S p)(w) = p(Jw), likewise C.
M_4 is a- and gamma-invariant of codimension 1, so M_4 = v^perp with A v = 0 (a(P) in M_4), C v = lam v;
kappa not in M_4 (R injective on M_4) means v not in ker kappa = H0. (<=) Put a = A^T, gamma = C^T on P,
M_4 = v^perp; order a basis of M_4 of gamma-eigenvectors with ker a first; each is a stage functional
(f in P_xi: T f = xi R f, S f = R(a f), a f in G_xi since R(a^2 + gamma a - xi a) f = 0) and R is injective on
M_4; a gamma-eigenvector f_5 outside M_4 has history a f_5 in a(P) in M_4 and R f_5 in R(P) = R(M_4). QED
Given v and lam, A and C are determined (V = H0 + Fv).

**Consequences** [P].
- ker Jbar = DQ/U (Jw in Q = J(DQ) iff w in DQ); ker A = DQ/U + Fv (dim 3), im A = Jbar(W/U) (dim 2).
- For an eigenvalue xi of C: V_xi cap H0 = {w in W: (t - xi)w in Q}/U ("eigen-elements"); its dimension is
  at most dim(Q cap (t - xi)F[t]) - x' <= 2, so dim V_xi <= 3 and rank(A|V_xi) <= 1 (A^2 = 0).
  **Exactly two eigenvalues of C carry A** (rank 1 each, blocks of dimension 2 or 3); all eigenvalues of C
  occur on ker A.
- kappa (spanning P cap K) is the functional with kernel H0. kappa in H (kappa(tw) = 0 for all w) iff
  C(H0) in H0 iff only one eigen-component kappa_xi is nonzero.

## 3. Normal form X1 for x' = 2 [P]

Let x' = 2, U = <u_1, u_2> without monomial, r = ord U (r >= 2 because DU lies in W, inside tF[t]).
DQ = U + DU + EU (E = tD), DQ/U has dimension 2, C maps class(Dw) to class(Ew) (w in U).
**Case X1**: no nonzero derivative of an element of U lies in U (then Dbar: U -> DQ/U is bijective).
Then DQ/U is C-invariant; C is diagonalizable there; an eigenvector class(Dw) with eigenvalue e means
Ew - e Dw in W cap Q = U. Comparing coefficients of t^(s-1) (s = ord w) shows e = 0 for the element of order
r; both eigenvalues 0 would give EU in U, so U spanned by monomials. Hence, with c != 0:
**U = <w, g>, g = (E - r)w, Ew in U, (t - c)g' = gamma w + delta g**, and w satisfies
[m(m - r) - gamma - delta(m - r)] w_m = c(m + 1)(m - r + 1) w_(m+1), so (top coefficient)
w_(m+1)/w_m = (m - d)(m + d - r - delta)/(c (m + 1)(m - r + 1)). Eigenvectors in DQ/U: y0 = class(w')
(eigenvalue 0), yc = class(g') (eigenvalue c). Not used: whether every X1-type U occurs; case X2 (some Dw in U)
is not treated.
*Why (t - c) g' lies in U* (i.e. class(g') is the c-eigenvector; this step was missing, filled in by check B,
B T1-2). C y0 = class(Ew) = 0 because Ew is in U, so a priori class(t g') = al y0 + c class(g') for some al, i.e.
(t - c) g' - al w' lies in U. Since g has order >= r + 1, both g' and t g' have order >= r, so the coefficient of
t^(r-1) in (t - c) g' - al w' is -al r w_r. Elements of U have order >= r, so al r w_r = 0, and al = 0 (r >= 2,
w_r != 0). (Check A gives an equivalent argument: the c-eigenvector is class(Dy) with ord y > r, and y = g + al w
with ord y > r forces al = 0.)

**Lemma E (Euler identity).** In X1, y0 is not in im A.
*Proof.* If A h = y0, then h = iota(s) + beta v with Js = w' mod Q, so s in w'' + DQ. From
t w'' = (Ew)' - w' = g' + (r - 1)w', t w' = Ew in U, t g' = c g' mod U: (C - (r - 1)A) h lies in V_c + V_lam.
For eigen-components h_xi with xi not in {c, lam}: (xi - (r - 1)A) h_xi = 0, so h_xi = 0 (xi != 0) or
A h_0 = 0 (xi = 0, using r >= 2; if lam = 0 the 0-component of the right side is beta lam v = 0). So
A h lies in V_c + V_lam (or V_c), but A h = y0 is a nonzero element of V_0, and 0 is not in {c, lam}
(resp. lam = 0 and V_0 cap V_c = 0). Contradiction. QED

**Proposition X1.** In X1: delta = 1, and H0 is C-invariant (kappa in H).
*Proof.* The eigenvalues of C are those on ker A = <y0, yc, v>: 0, c, lam. im A is a C-invariant plane in
ker A not containing y0 (Lemma E). If 0, c, lam are distinct, im A = <yc, v> (blocks: V_0 = <y0>,
V_c, V_lam of dimension 2); if lam = c, the 2-dimensional block at 0 has ker = im = <y0>, excluded; if
lam = 0, V_0 has dimension 3 and V_c dimension 2. In both remaining cases yc in im A: yc = A h1,
h1 = iota(s1), s1 in g'' + DQ. With (t - c)g' = gamma w + delta g and t g'' = c g'' + (tg' - cg')' - g':
(C - c + A) h1 = (const) y0 + delta yc. Comparing components (A h1 = yc lies in V_c): delta = 1 and
h1 = (const) y0 + h1_c with h1_c in V_c. So V_c = <h1_c, yc> lies in H0, and V_0 = <y0> (distinct case)
lies in H0, resp. (lam = 0) kappa vanishes on V_c. In both cases only one eigen-component of kappa is
nonzero. QED

## 4. Construction of the counterexamples [P for the construction, X for the examples]

x' = 2 (`cand_c.py`): w from the recurrence with delta = 1, c = 1; s1 = g'' + (gamma/c) w';
s2 = q/(t - lam) for q in Q_1(U), q(lam) = 0 (an eigen-element at lam; for lam = 0, s2 = q/t);
W = U + <w', g', s1, s2>. By Proposition R the configuration exists when V = <y0> + <h1, yc> + <h2, v>
with h2 = iota(s2), v = Jbar s2 not in H0, and the blocks are as in Proposition X1 (A h2 = v, C = lam on
V_lam). This needs dim W = 6, W cap Q = U, b = 3, no monomial; these hold for most parameters [X], fail for
some (degenerate cases d close to r, logged with b < 3).
x' = 1 (`cand_x1.py`): *case K2* of x' = 1, defined as: U = <u>, and DQ/U = <class(u'), class(tu')> is
C-invariant, with eigenvalues 0 and mu. (The name is used only in this note; it is unrelated to condition (K2)
R a = S of [IP] Lemma 3. The first version also named a "case K3", which was never defined; it is dropped, B T1-3,
A HT-4.) The constructed family is the subcase of K2 given by the analogous condition
from the Euler identity t(tu')' = (t^2 u')' - tu', which gives u_m/u_(m-1) = (m - d - 1)(m + d - r - 1)/(mu m(m - r));
W = <u, u', tu', (tu')', s2>, s2 an eigen-element at lam.

Exact results (`verify_exact.py`; independent: `verify_block.py` with `core.py` modulo 101, 1009, 1000003):
| file | x' | x | b | nodes of the block | dim W(4) | xclos levels | killable |
|---|---|---|---|---|---|---|---|
| ex/cc_2_8 (r=2, d=8, lam=3) | 2 | 6 | 3 | 0,1,1,3 then 3 | 2 | 3, 5 | no |
| ex/cc0_2_9 (lam=0) | 2 | 6 | 3 | 0,0,1,1 then 0 | 2 | 3, 5 | no |
| ex/x1_2_7_3, x1_2_8_3, x1_3_8_-1 | 1 | 5 | 3 | 0,1,1,lam then lam | 1 | 3, 5 | no |
Negative control: changing one coefficient of s2 (`ex/neg_cc.json`) gives no valid ordering [X].
Both checks reproduced all five examples exactly over Q with their own code (block of four new stages with R
injective, down stage, W(4) = U; levels 3, 5; not killable) and the negative control (check A Section 3.1, check B
Section 2, which also covers `ex/x1_2_8_0`).
Sweeps (`sweep_c.py`, workstation, logs `logs/sweep_*.log`; r = 2..6, d up to 12, lam in {3, -1, 2, 5, 1/2, 0}
or {3, -1, 2, 5, 1/2, -3}, three choices of q): **305 records with x = 6, b = 3 and 360 with x = 5, b = 3; every one
has exact levels (3, 5), closure 5 (< 9, resp. < 8), so S_2 = P, and none is killable** [X, check B's `xclos.py`].
**Corrected count (B T1-1):** for fixed (r, d, lam) the space W does not depend on the choice of q (s2 is determined
modulo U up to a factor, unless q falls in (t - lam)U and the space degenerates) [P, check B Section 2], so these
are **102 and 120 distinct spaces** (each parameter triple appears with three seeds; recounted from the logs
2026-12-11 [X]). The block itself was confirmed modulo 1000003 (`verify_block.py`) in 266 resp. 300 records (89
resp. 100 distinct spaces); the others are the lam = 1/2 cases, where the sweep did not pass the node 1/2 to
`verify_block.py` (a limitation of the sweep, not a failure). Of the remaining 295 records, 286 are degenerate
(b <= 2) and are not configurations. **Nine records ended with an IndexError in the generator** and were not
reported in the first version (B T1-1, A HT-4): lam = 1/2 with (r, d) = (2, 9), (2, 11) (x' = 2) and (4, 7)
(x' = 1), three seeds each. Check B's own sweep covers these parameters: (2, 9) and (2, 11) give configurations
with a block, (R1), (R2), not killable; (4, 7) is degenerate (b = 1) [X, check B]. The conclusions do not change.
Condition (H) of [IP] was not computed in the sweep (A HT-2). In the cases checked one by one (`ex/cc_2_8`,
`ex/cc0_2_9`, `ex/x1_*`) it holds exactly (kappa lies in H, and S_2 cap K = <kappa>; confirmed by check A
Section 3.1 [X]). Check B's own implementation of the two families (r = 2..7, d = r + 3..14, eleven values of lam;
270 distinct configurations with x' = 2 and 330 with x' = 1) found (R1) and (R2) in all 600 [X, check B Section 3.1].
Whether this implies (H) in those 600 (via [IP] Proposition 1 (i), with S_2 = P) is an inference of the corrections
agent that neither check made; it is not checked, so (H) is claimed only for the cases checked one by one.

## 5. Why [HN]'s data missed them

[HN] Section 3.2 tested random first blocks in spaces of check A's families. The first version of this section
said: a block of 4 followed by a down stage requires DQ_1(U) inside W (Lemma B), which random members of these
families do not meet. **That explanation is wrong for the chain family** (A HT-1) [X, check A]: in the 13 b = 3,
x >= 5 chain spaces of `../h1_next/logs/partial_b3_chain.log` that had blocks of length 4, all 156 new random first
blocks of 4 that check A drew exactly have DQ_1(U) inside W, and none is followed by a down stage. The actual
obstruction is that all 13 spaces have dim S_2 = 4 < 5 [X, check A]. Corrected statement:

A block of 4 followed by a down stage needs P = M_5 = Q_1(U)^perp inside S_2 (so dim S_2 >= 5), b'' = 2, and
DQ_1(U) inside W ([HN] Lemmas A, B). In the 13 chain spaces of [HN] that had blocks of length 4, dim S_2 = 4
[X, check A], so the 78 blocks there could not be followed by a down stage (this does not depend on the block). The
60 blocks in pointmix spaces were not tested (their spaces were not logged). The 138 blocks were therefore not
evidence for T1(3).

Disagreement between the checks: check B (HN-2, and its Section 3.2 table) repeats the first version's explanation
(random families do not produce DQ_1(U) inside W) without testing it on [HN]'s spaces; check A tested it exactly on
the chain spaces and found it does not apply there. Both checks agree that the 138 blocks are not evidence.

## 6. Lemma K and the reduction of T1k(3) [P]

**Lemma K.** In the configuration (P = M_5 = direct sum of P_xi, P cap K = <kappa>), assume kappa in H. Then
every stage functional f (any node c) with history g in P lies in N_c + P.
*Proof.* T kappa = 0 gives gamma kappa in P cap K, so kappa lies in a single P_mu. (a + gamma - c)g lies in
P cap K, so (a + gamma - c) g = theta kappa. Components: g_xi = 0 for xi not in {c, mu} (invert
xi - c + a, and a g_xi = 0 from a^2 = 0); g_c is in ker a, so in L_c (if mu != c); if mu = c, a g_c = theta kappa
gives S g_c = 0, so g_c in L_c too. If mu != c, g_mu = theta[kappa/(mu - c) - a kappa/(mu - c)^2], and
phi = f + g_mu/(mu - c) + l_mu/(mu - c)^2 (l_mu = a g_mu) satisfies (T - cR) phi = 0 and S phi = R g_c, so phi
is in N_c and f - phi in P. If mu = c, f itself is in N_c. QED (This is [IP] Proposition 1 (ii) with one node.)

**Corollary.** If kappa in H and S_2 = P (every N_c lies in P; equivalently every element of every N_c vanishes
on U, since it then vanishes on JU and tU), every stage functional with history in P = M_5 lies in N_c + P = P =
M_5. So no stage at all can follow the down stage (B T1-4; the first version said only that no later stage can be
new): the stage basis cannot be extended past f_5, while a kill needs m = x + 3 >= 8 stages. So W is not killable.
**So T1k(3) follows from (R1) kappa in H and (R2) S_2 = P for every configuration.** (R1): proved for x' = 2 in
case X1 (Proposition X1); open for X2 and for x' = 1 outside the constructed family of case K2 (Section 4).
(R2): open; true in every example [X]. Both checks confirmed Lemma K, the Corollary and this reduction [P]
(check A Section 3.5, check B Section 4.8). Check B remarks that Lemma K with (R1) alone shows that every stage
after the down stage lies in S_2 + P, so (R2) is exactly the statement that S_2 adds nothing outside P.

## 7. Files and reproduction

| file | purpose |
|---|---|
| `numsearch.py`, `numsearch2.py` | numerical searches (Section 1 of Summary, item 6); logs on the workstation, summarized here |
| `x2a.py` | exact Groebner test of one ansatz in case X1 (c = 1), as defined in the file's header: W = U + <w', g'> + <w_h, g'' + b1 w' + b2 g'> with w_h = w'' + a1 w' + a2 g', and the condition t w_h - mu (t - 1) w_h' in Q_1(U) (or (t - 1) w_h' in Q_1(U)). The first version called this "subcase (a) of NOTES Section 4" without defining it (B T1-3). Its solutions have b = 2, consistent with Lemma E; not checked by either check. |
| `cand_c.py`, `cand_x1.py` | construction of the local counterexamples (x' = 2, x' = 1) |
| `verify_exact.py` | exact verification of a block of 4 + down stage (sympy, over Q) |
| `verify_block.py` | the same modulo p with check A's `core.py` (copied unchanged with `kills.py`, `families.py`) |
| `nodes.py`, `diag_cand.py`, `diag2.py` | special nodes; diagnostics of a failed early candidate (r = 2, not in tF[t]) |
| `sweep_c.py`, `run_ws_sweep.sh`, `run_ws_sweep2.sh` | family sweeps with check B's exact closure `xclos.py` |
| `ex/` | examples (JSON rows: coefficients of t^1..t^d; `.txt` versions with a trailing 0 for xclos) |
| `logs/` | sweep logs |

Reproduce item 1: `python3 -B cand_c.py 2 8 3 1 ex/cc_2_8` then
`python3 -B verify_exact.py ex/cc_2_8.json ex/cc_2_8_U.json 0,1,3` and
`python3 -B ../checks/h1_lemmaIprime_b/xclos.py 1 ex/cc_2_8.txt`.
No Runge-Kutta method was computed.

## 8. For a checker

1. Proposition R (both directions), and that W cap Q = U.
2. dim V_xi <= 3 and "exactly two eigenvalues carry A".
3. Normal form X1, Lemma E, Proposition X1 (the component arguments).
4. Lemma K and its Corollary.
5. Rerun `verify_exact.py` on `ex/cc_2_8` and `ex/x1_2_7_3`, and `xclos.py` on them.
