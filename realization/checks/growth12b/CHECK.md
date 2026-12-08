# Check of `../../growth12/NOTES.md` from its statements: d_10 >= d_8+5 and d_10 >= 17

Date: 2026-12-09. One AI agent that did not write the notes and did not read `../growth12a/`. Not peer reviewed, not formalized.

## Verdict

- **Theorem 2 (d_10 >= d_8+5 for p >= 18) is correct**, given the quoted results of [S2], [G9], [G10], [C10], [C11].
- **Theorem 1 (d_10 >= 17 at every end for p >= 20) is correct**, given these and the first twelve stages of [G9b]. No counterexample was found.
- **No error. Four short omissions** (Section 3), all closed here; one of them is a formula quoted from [G9] that is not the formula in [G9].
- **Case A is also excluded by a search of my own, modulo primes and exhaustive there** (Section 4.1), also for the states gamma and for dim F_4 = 4, where the searches of the author decided nothing. For all type A starts the search gives exactly the orders and dimensions of Sections 4 and 5 of the notes.
- **The table of stage bounds is correct** for all orders 18 to 100. Theorem 2 alone changes no bound.

Labels: [P] by hand here; [X] exact; [M] modulo a prime; [N] numerical (not used); [Q] quoted, not proved again.
[S2] = `../../superlinear/step_two/NOTES.md`; [G9], [G9b], [G10] = `../../growth9/`, `../../growth9b/`, `../../growth10/NOTES.md`; [C10], [C11] = `../growth10/`, `../growth11a/CHECK.md`; [C16] = `../order16_end/CHECK.md`, Section 3.
Notation of the notes. d_k = dim F_k; R_k(m): rows on the stages <= m orthogonal to F_k; K_k(m): those that act as 0 on V_k = <t,...,t^k>; U_k(m): polynomials killed by R_k(m), u_k = dim U_k; order of a stage: largest k such that it is not a pivot of F_k; n_j: number of stages of order exactly j, n_j = d_(j+1)-d_j.

**How independent this is.** I derived the list of cases and the final contradiction of Section 3 from the lemmas of [G10], [C10] before I read that section. But my listing of the statements also showed the first words of many proof lines, so this was not blind. For Sections 4 and 5 I have no proof of my own; I recomputed every step. The programs are new and use none of the formulas of Section 5.

## 1. Statement by statement

| statement | verdict | how |
|---|---|---|
| Section 1, list of sequences A to E | complete | [P] d_9 = 14, d_8 is 11 or 12; three steps >= 2 from d_5 to d_8 |
| (M9) | correct, also for the rows at the right end (3.1) | [P] |
| Lemma 3 | correct | [P], including the annihilator I_2(X), ..., I_(N+1)(X); [M] exhaustive, 4.3 |
| Lemma 4 | correct; the exceptions are exactly j0 >= k-1 (h != 0) and one nonzero moment at k-1 or k (h = 0) | [P]; [M] exhaustive, 4.3 |
| Section 3, (a), (b), (c) and cases 1 to 4 | correct, complete | [P], own derivation |
| Section 3, e0 = 1 | correct | [P], own derivation, same argument |
| Section 3, form (4.3) when the seventh row is the down stage | correct | [P]. The point is real: A is injective on R_10(s8) and on R_9(s8-1), but not obviously on R_9(s8) |
| Section 3, (4.3) impossible | correct | [P], own derivation, same argument |
| 4.1, [G9b] before (P5) without d_9 | correct | [P] read again: only d_5, ..., d_8 are used |
| 4.1, opening II, gamma, q_9 = 0 is empty | correct | [P]; [M] 4.1 |
| 4.2, 4.3 | correct | [P]; [M] 4.1 |
| 4.4, 4.5, 4.6, (NG) | correct | [P]; [M] 4.1, 4.2 |
| (5.1) | correct, one quoted formula must be derived (3.2) | [P] |
| 5.1, (5.2), (5.3) | correct | [P] |
| 5.2, (5.4) | correct | [P]; [M] 4.2 |
| 5.3 (ph, c in {x,y}; dim Q_3(nu) = 9; order of nu) | correct | [P]; [M] exhaustive, 4.2 |
| 5.4, 5.5 | correct (3.3) | [P]; [M] exhaustive, 4.2 |
| Range, both ends | correct (3.1) | [P] |
| Bounds | correct | [X] Section 5 |

## 2. The errors that are typical for this series

- *Statements proved under d_9 = 13.* [G9] fixes d_5, ..., d_9 = 5, 7, 9, 11, 13 at the start. I went through what is used here: (F), (Inj), (E), Lemmas 1 to 3, Proposition 4, the first step of Proposition 5. None of them uses d_9. Proposition 5 itself is not used.
- *Functionals instead of rows.* ep A = f1 as rows uses K_7(16) = 0. h1 = ep and h3Z = 0 are used only on V_8. The rows h_iA in 5.5 use K_9(18) = K_9(19) = 0. All are available.
- *A down stage taken as a row of the next space.* s8 is a rho in the remaining case of Section 3, so its row is in R_10(s8).
- *Monomials.* Excluded by (L1) for planes and by dim Q_2 = 6 for v0 and nu. Psi with few nonzero moments are treated separately, and the list is complete (4.3).

## 3. Omissions, closed here [P]

**3.1 The right end.** Section 3 uses (M9) and Lemma 4, so Theorem 2 at the right end (types II, III of [S2]) needs F_(j+1) = F_j+AF_j+DF_j+<(j+1)AD^j z-D^(j+1)z> for the transposed form. This holds: in E_(j+1) = E_j+AE_j+DE_j write each element of E_j as an element of F_j plus multiples of D^i z, i <= j; for i < j the column (i+1)AD^i z-D^(i+1)z is already in F_j.

**3.2 (5.1), case (S2).** "m2 = ta1 psi-si1 chi ([G9])". The formula in [G9] is m2 = -(1+si)chi-si' psi; it is derived from a second row f2 and leads to the contradiction there. The formula needed here follows from f1 alone: c_12 = w = x. The entries at stage 12 are g1 = -chi, from g1(C-y) = mu psi+(y-w)chi, and g2' = be chi/(w-y), if m2 = al psi+be chi. By (D) f1(C-w) = si1 g1+(y-w)g2' is 0 at stage 12, so be = -si1. The two formulas together are the contradiction of [G9].
In this case l2 = g2A contains g1 and is not in M. Only the independence of f1, g1, g2, l1, l2 is used later, and this holds.

**3.3 5.5, exchange of stages.** nu is not 0 at the stages 19 and 20, so s_j = 0 means a_(21,j) = 0, and the exchange is allowed. The stages up to 18 do not change, F_10 stays exhausted at 17. The argument for (A nu)_20 != 0 needs only K_9(18) = 0, the row h2 of the new stage 19 and the normalization m0 = 0, so it applies to the new pair.

**3.4 4.2 and (5.1) "one level lower".** Level 1 of [G9], Proposition 4, for psi, chi needs K_5(11) = 0 and K_6(12) = 0; (P) for g needs K_6(12) = 0 only. Both hold in type B, although K_6(13) != 0 is assumed there. The step si = 0 in (5.1) uses (Z) for the row below, which is also available.

## 4. Searches

### 4.1 `tail12.cpp`: the stages after a given stage m [M]

The columns that vanish on the first m stages are generated by a few columns with known polynomials. A stage gives a functional e with e(Cw) = c e(w) and e(Aw) in the span of the earlier functionals. The program follows all possibilities, for all nodes and coefficients in F_P, and merges states with the same span.
From level 8 on (7 for m = 7) the generated space is the whole space, so the order of every stage is exact. A stage is rejected if its order has no place left in the sequence d_k.
*Complete* means that every polynomial of degree <= 10 is nonzero at some stage; this is necessary for p >= 20.
Used as quoted facts: (F), (K0); the stages 1 to 7 (dim F_4 = 3: openings I and II) or 1 to 8 (dim F_4 = 4) from [C16], [G9b]; with PRUNE=1 also (L2) and Lemma 3 (a) of [G9], and for opening I the exclusion of O1 (d_5, d_6, d_7 = 5, 7, 9).

**Case A, all openings** (start after stage 7 or 8; alpha, beta, gamma included):

| P | dim F_4 = 3: starts, deepest stage | dim F_4 = 4: deepest stage |
|---|---|---|
| 13 | 23, stage 14 | 13 |
| 17 | 31, stage 18 | 13 |
| 19 | 35, stage 14 | 13 |
| 23 | 25 of 43 (stopped for time), stage 18 | not run |

P = 13, 17, 19: all starts, all states, nothing cut off; P = 23: opening I completely, opening II for k = 2, 3, 4. **No state is complete, none reaches stage 19.** P = 17 agrees with the stage 18 reached by the author.

**Case A, type A, more generally** (start after stage 10, every v in V_5 and every u in V_6, whether or not the first ten stages exist). P = 13: all 472972 starts, none cut off, none complete. The states after each stage, with no other pattern:

| after stage | orders from stage 11 on | u_6, u_7, u_8 | states |
|---|---|---|---|
| 13 | 7 7 8 | 1 4 7 | 256792 |
| 14 | 7 7 8 8 | 0 3 6 | 33022 |
| 15 | 7 7 8 8 9 | 0 2 5 | 1446 |
| 16 | 7 7 8 8 9 8 | 0 1 4 | 17140 |
| 17 | 7 7 8 8 9 8 9 | 0 0 3 or 0 1 3 | 90234, 16360 |
| 18 | ... 10 | 0 0 2 (K_8 = 0) or 0 1 3 (K_8 != 0) | 22548, 3648 |
| 19, 20 | ... 10 10 | 0 0 2, then 0 0 1 | 96, 32 |
| 21 | | | **0** |

These are the statements of 4.2, 4.4, 4.5, 4.6, 5.1, 5.2 and 5.5. P = 17: a random sample of 60000 of 1703472 starts gives the same patterns, up to stage 19 (`logs/A_pairA_17_sample.log`).

**Controls.** The same program with one hypothesis dropped (random thinning of the states):
- one random set of 200 starts after stage 10, P = 13: d_10 = 16 ends at stage 18; **with d_10 = 17 and with d_10 = 18 complete states are found** (`logs/control_d10.log`);
- d_5, ..., d_10 = 5, 7, 9, 12, 15, 18 from stage 7, P = 13: complete states (`logs/control_BC.log`, four starts, three of them chosen because a first run had found complete states there).
So degrees <= 10, with my conditions after stage 10, do not exclude d_10 = 17 modulo 13. This does not show that such an opening exists: the first ten stages were not built.

**Type B from stage 10** cannot be excluded by this start: for v = 12t+2t^3+t^5 modulo 13 the search goes on beyond stage 20. The contradiction in 4.3 uses the rows of order 6, which end at stage 10 or before. With the start after stage 7 or 8 these rows are included, and nothing is left.

**Cases B, C, D** (excluded by Theorem 2). The families are too large for a complete search, so these are samples (`logs/S_summary.log`): P = 13, one seed, dim F_4 = 3 and 4: no complete state; u_10 >= 5 (B), >= 8 (C, D).
- *B has a valid control:* with d_9 = 15, d_10 = 18 the same thinning finds complete states in 18 of 23 starts.
- *C, D have none:* short runs with more stages of order 8 or 9 found no complete state either, so these samples show little.
- **Case E was not searched.** For C, D, E the support is the proof by hand only.

### 4.2 `sec5.cpp`, then `tail12.cpp`: Section 5 without its formulas [M]

All functionals f1, h1 and all x, y, z, eta with the form (5.1), (5.2), exhaustively for P = 13, 17, 19, 23 (`logs/sec5.log`). If K_8(18) != 0: x, y != z always; dim Q_2(nu) = 6 gives dim Q_3(nu) = 9 and order 1 at 0 in all cases (1309, 3300, 5474, 10206).
From each of the 113, 212, 312, 472 different nu the stages after 18 were searched, for all nodes and couplings: **the node of stage 19 is always x or y, at most one state is left after stage 20, and there is never a stage 21.**
*Control:* with two more stages of order 9 (d_10 = 18) complete states are found from all 113 nu (P = 13).

### 4.3 `lemmas34.py`: Lemmas 3 and 4 [M]

- Lemma 3: all 21 special planes with n <= 9, N >= 1, all x, x', ka. P = 17, 19, 23, 29: no F != 0 for x != x'; for x = x' there are 20 triples (control). P = 11, 13: solutions, because n+m can be divisible by P.
- Lemma 4: k = 7 and 9, all h, mu', w, psi, P = 11 to 19. Rows chi of order exactly k exist only for h != 0, j0 = k-1 or k, and for h = 0 with the support {k-1} or {k} of psi. These are the cases treated separately in Section 3 and 4.5. Without (D) there are further solutions, so (D) is needed.

## 5. Stage bounds [X]

`bounds12.py` imports nothing from the repository. N(2,2..5) = 13, 18, 23, 28, N(3,2) = 25, as in [S2]. Both columns of `growth12/logs/count12.log` are reproduced at all 83 orders.

| p | 20 | 21 | 22 | 24 | 25 | 26 | 28 | 29 | 30 |
|---|---|---|---|---|---|---|---|---|---|
| before | 41 | 44 | 47 | 53 | 56 | 59 | 65 | 68 | 71 |
| Theorem 2 alone | 41 | 44 | 47 | 53 | 56 | 59 | 65 | 68 | 71 |
| d_10 >= 17 without Theorem 2 in the count | 42 | 45 | 48 | 54 | 57 | 60 | 66 | 69 | 72 |
| both | **42** | **46** | **48** | **54** | **58** | **60** | **66** | **70** | **72** |

No other order up to 100 changes. At the orders 21, 25 and 29 the last unit comes from Theorem 2 at a right end without an end column.

## 6. Not checked

- The quoted results: [S2]; Lemmas 4 to 6 of [G10] with the repairs in [C10]; the first stages in [C16] and [G9b]; lem:two, lem:growth, lem:opening and the facts for h != 0 in `short_proofs.tex`. I read the parts of [G9], [G9b] that are used, but did not prove Lemma 3 of [G9] again.
- `growth12/algebra.py`, `planes12.py` were not run; my programs replace them.
- The searches are modulo primes, with nodes and coefficients in F_P. They do not see openings whose nodes lie only in an extension field, and they prove nothing in characteristic 0. P = 13 is too small for some planes of degree 8 (4.3).
- Whether d_10 = 17 is attained.

## 7. How to reproduce

Laptop, one thread, each under 1 minute (build outside the repository):

    python3 bounds12.py                                                     logs/bounds12.log
    python3 lemmas34.py 3 P (P = 17, 19, 23, 29);  python3 lemmas34.py 4 P k (P = 11..19, k = 7, 9)      logs/lemmas34.log
    c++ -O3 -march=native -std=c++17 -DP=13 tail12.cpp -o t13;  c++ -O2 -std=c++17 -DP=13 sec5.cpp -o s13
    ./s13 nu13.txt;  F0=9 MO=9 V=1 ./t13 list:nu13.txt 0 0 0 0 0 0          logs/sec5.log          (control: ... 0 0 0 0 0 2 with PER=8 KEEP=100)
    PRUNE=1 SPLIT=2 ./t13 m8 0 1 1 2 3 2 1000000                            dim F_4 = 4, case A, 14 s
    FIRST=0 PRUNE=1 HIST=13 FROMQ=a MODQ=5 ./t13 pair 0 0 0 2 3 2 400000    a = 0..4               logs/A_pairA_13.log
    PER=15 KEEP=400 PRUNE=2 SAMPLE=200 SEED=2 ./t13 pair 0 0 0 2 3 n 100000   n = 2, 3, 4          logs/control_d10.log

Longer runs (one core each): `run_long.sh`; logs `A_m7_P.log`, `A_m8_P.log`, `S_*.log`. The numbers after START are n_4, ..., n_9 after stage m.

*Errors on the way:* the first version of `tail12.cpp` used only the part of F_k generated by v and found false complete states for d_9 = 13; the zero columns z and (K0) were missing.
