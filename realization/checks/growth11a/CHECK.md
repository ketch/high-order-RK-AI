# Check of `../../growth11/NOTES.md`: after growth 2 the next growth is at least 4, for k >= 13

Date: 2026-12-08. Check by one AI agent that did not write the notes. Not peer reviewed, not formalized.

## Verdict

- **Theorem 1 is correct** (k >= 13, 2(k+1) <= p, tableau with the fewest stages, both ends, characteristic 0), given the quoted results listed in Section 5. I found no error that affects it.
- **One real gap, in Section 5.3, case D = k-2, N = 8:** the proof uses (5.2) for i = 5, but (5.2) is stated and valid there only for i <= N-4 = 4. The gap is closed in two ways: directly (Section 2.1), and by a shorter proof of 5.1 and 5.3 in which no index range is needed (Section 3).
- **Four smaller omissions** (Section 2.2 to 2.5), all closed. One inaccuracy in Section 6 (not used for Theorem 1): the three "arbitrary" nodes are not arbitrary, and ka = -1 must be excluded.
- **The table of lower bounds is correct** at all orders 18 to 100: 78, 82, 85, 89, 92, 96, 99, 103, 106 at orders 32 to 40; 141, 178, 252, 340 at orders 50, 60, 80, 100. Nothing changes up to order 31.
- **The eight rows of Section 6 exist.**

**The repairs in Section 2 and the shorter proof in Section 3 are mine and were checked by nobody else.**

Labels: [P] proved by hand here; [X] exact over Q or integers; [M] modulo a prime; [Q] quoted from an earlier file, not proved again.
Notation of the notes. In particular d_k = dim F_k; R_k(s): rows on the stages <= s orthogonal to F_k; V_k: polynomials f of degree <= k with f(0) = 0; X(s): rows of R_k(s) that act as 0 on V_k; s_X: first stage with X(s_X) != 0; U_k(s): elements of V_k killed by R_k(s); x = dim U_k(s), b = dim U_(k+1)(s)-x; alpha, beta, rho: stages of order k, k+1, >= k+2; Z = R_k(s), W = R_(k+1)(s); la(r): last stage of the row r; J: integral from 0; Q_1(U) = U+tU+JU.
I_j(X): f -> j-fold integral of f from 0 to X. (N): if rC = cr+r', then r' is 0 at all stages with node c. [S2], [G9], [G10], [CK] as in the notes.

## 1. Statement by statement

| statement | verdict | what was checked |
|---|---|---|
| (N), (Run) | correct [P] | (Run) needs g_0, g_1, g_2 in W, g_3 only in Z |
| Lemma 1 | correct [P], two proofs | The proof in the notes, line by line. Also the different proof in `../step_two/CHECK.md` ("Stronger Lemma 4", k >= 5), recomputed here; until now nobody else had checked it |
| Lemma 1 (T1), (T2) | correct [P] | Formulas for etaC, u_1C, u_2C recomputed. They need only: X = 0, the row that acts as s^k is in Z, and s^k, s^(k-1) (or s^1, s^2) are in W on V_k. So their use in 5.3 is justified |
| Lemma 1 (ii) | correct [P] | g_3 = 0, g_2 = 0; U = hK[z]_(<x); the number of nonzero roots of h is at most 1 because x >= 2; N >= 2, N = 1, N = 0 |
| Lemma 2 | correct [P], [M] | The case distinction is not needed (2.5) |
| Lemma 3, M is a beta, seven rows before M | correct [P] | Simpler: the last beta always comes after the last alpha (2.2) |
| **Lemma 3, dim K1 <= 2+e0** | correct [P] | dim(G cap GA) >= 1+e0 inside R_k(M), which has dimension 5+e0. K1A and G1A lie in G and meet exactly in YA by injectivity |
| **Lemma 3, entry at M, q = 4** | correct [P] | The entry of fA at M is 0 for f in Y, so it is a functional on K1/Y = ker A on Q, where C is diagonalizable: an eigenvector ps exists. im A = ker A and AC = CA give f in the same eigenspace |
| Lemma 3, last step | correct [P] | phC = x'ph+vf1+f2; f1 is 0 at la(f2), since la(f2) > M' and x != x' |
| Section 4, list of cases | complete [X], [P] | `cases11.py`: all sequences of events, from the statements. Largest k = 13, only with eleven rows, then a down stage (a rho), then a plane. The next largest value is 11 |
| Section 5, "at least the last seven stages are not alpha" | correct [P] | Lemma 1: three rows before the second alpha |
| 5, form of U from [G9], Lemma 3 (a) | correct [P] | Proved again, with 2(k+1) <= p only (2.3) |
| 5.1, U != <p,Jp> | correct [P], [X] | gg' = a+1 = n(n-a) only for n = a+1, and then U contains a monomial |
| **5.1, one chain** | correct [P], [X] | Two proofs: Kronecker form of the pencil (restriction, shift) from the annihilator of U+zU (dimension N-1) to that of U (dimension N), which is injective for every parameter value; and the explicit form in Section 3 |
| 5.1, formula for G_iC, xi != 0 | correct [P], [X] | For N = 2 the recurrence is also valid; for N = 1 there is no G_iC, and 5.2 (r = 10) still holds |
| (5.1), entries at stages that are not last stages | correct [P] | Such an entry is a combination of the entries at later last stages |
| 5.2, r >= 3, r = 2, r = 1 | correct [P], [M] | One step is omitted for r = 2 (2.4). "Only the rows with entry 0 at this stage" removes exactly this last stage, so six stages that are not alpha remain |
| **Lemma 4** | correct [P], [M] | Numbers of indices in the worst case g = 2, M = 9: E^1 needs a gap of three in [2,8] minus one index; E^2: i = 4..8, five zeros (three needed); E^3: i = 5..8, four zeros (four needed, so M = 9 is just enough) |
| 5.3, D is k-1 or k-2, d <= 2, N >= 8 | correct [P] | W on V_k is the annihilator of Q_1(U): both have the right dimension, 9 = 13-4 |
| 5.3, at most g_0, g_1, u_1 above T | correct [P] | u_1 is nonzero above T only at nodes 0, the g_i only at nodes xi, so they are independent there, and Z_(T-1) = <gh_j, ..., gh_(N-1)> |
| 5.3, D = k-1 | correct [P], [M] | (5.2) is needed for i <= 6 = N-3. E^1: at least two values of i remain, so its node is c |
| **5.3, D = k-2** | **gap in the index range for N = 8; closed** (2.1) [P], [M] | The comparison of the two recurrences is correct where both hold |
| Section 6, eight rows | confirmed [X] | `example8own.py`; nodes: see 2.6 |
| Section 7, table | confirmed [X] | `bounds11.py`, Section 4 |
| Section 9, `flags.py`: ranks 4, 5, 5, 3 for r = 0, 1, 2, 3 | same numbers [M] | `ends11.cpp`, own code, other primes |

**Quoted facts with three beta instead of two.** (Q1), (Q4), (Q5), Lemmas 1 to 5 of [G10] and the repaired Lemma 4 (ii) do not mention the number of beta. (Q2) is about a prefix with one beta. Lemma 6 of [G10] is applied only to prefixes with exactly two alpha and two beta and X = 0; its use of (Q3) is covered by Lemma 1.
(Q6) and the injectivity of A are used only for X(s) = 0. Lemma 5 and Lemma 3 (a) of [G9] are applied at s_X, where X != 0; they need only that F_(k+2) is exhausted there (2.2). The false statement "deg U <= 8" of [G10] is not used: D = k is treated in 5.2.

## 2. Gaps and repairs

**2.1 D = k-2, N = 8 (d = 2).** The notes state (5.2) for i <= N-4 = 4. Both subcases then use that gh_5 has the node xi at its last stage, and the second one uses the second recurrence for i = 5. *Repair [P]:* in these subcases be = 3 or be = 2. (5.2) for i = N-3 holds if the value of g_(N-2) at t^k/k! is chosen by the recurrence, (k+N-2-be)G_(k+N-2) = xi G_(k+N-3). This is possible since k+N-2 != be.
(The row that acts as s^k is in W for D = k-2, so this value is free.) With (5.2) for i = 5 all steps of the notes are valid. Section 3 gives a second repair.

**2.2 "F_(k+2) is exhausted" [P].** The table in Section 4 needs that no pivot of F_k comes after the last beta. This is not said. It is true: if tau is the last pivot of F_j (j <= p-1) and y in F_j starts at tau, then Ay and (C-c_tau)y are in F_(j+1), start later, and are not both 0 ((F1) of `growth/PROOF.md`; the tableau has the fewest stages).
So the last pivot of F_(j+1) is after that of F_j: the last alpha comes after all pivots of F_k, and the last beta after the last alpha. This also shows at once that M in Lemma 3 is a beta.

**2.3 Lemma 3 (a) of [G9] for 2(k+2) > p [P].** In [G9] the functionals f_i of the stages after m span the dual of the space of degree j+2, which needs 2(j+2) <= p, here p >= 30. Theorem 1 assumes only p >= 28. *Repair:* it is enough that the f_i span the dual of Q_1(U), of dimension 4 and degree <= k+1. The identities in degree k+2 hold because the columns are in F_(k+2) and vanish on the stages <= s_X.
I went through all cases of the pencil with this: the f_i span at most 2 dimensions of the dual unless det = const t(t-X) and the exponents at X are (0,0). (A singular pencil gives a monomial in U.) The stage bounds do not depend on this point, since they use only k+2 <= p/2.

**2.4 5.2, r = 2 [P].** "l is 0 on G_3, ..., G_7 by (5.1)" does not follow from the support {0,1,be+2} given before. But (5.1) shows that an entry G_(be+1)* can occur only for be = 0, so the support is in {0,1,2}. (For the planes be = -2, see Section 3.)

**2.5 Lemma 2, shorter [P].** f1A always ends at M' (otherwise rho or 0 would be in the image), so take h' = f1A. The entry of (Q6) for f2 at M' gives s13 = -1 without any assumption of independence; (Q6) for f1 gives the node x at M', and s1 = f1(C-x) would be 0 there. So the second case of the proof is not needed.

**2.6 Section 6, nodes [X].** For every node c the functionals e with e(wC) = c e(w) on W form a space of dimension 2, so each node can occur at most twice. Since 1 and 1+ka occur twice already, the three remaining nodes must be different from 1 and 1+ka and not all equal, 0 can occur only once more, and ka != 0, -1. This does not affect the example.

Also: "xi != 0, since otherwise U would be spanned by monomials" should read "U would contain a monomial" [P]; this is enough.

## 3. A shorter proof of 5.1 and 5.3 [P], [X]

**The functionals that kill U are explicit: they are I_2(X), ..., I_(N+1)(X), and xi = X, be = -2.**
*Proof.* Let p_m = (J^m z1)(X), q_m = (J^m z2)(X). J^m t = tJ^m-mJ^(m+1). Apply J^m, m >= 1, to the two equations for z1, z2 and evaluate at X: X p_(m-1) = (a+m)p_m-g q_m and m q_m = g'p_m. With gg' = n(n-a): **m X p_(m-1) = (m-(n-a))(m+n) p_m.** The second equation at t = X gives p_0 = 0. So p_m = q_m = 0 for 1 <= m <= n-a-1 = N.
So I_2(X), ..., I_(N+1)(X) kill U. They are independent on the degrees d..D (a relation is a polynomial of degree <= N-1 in the degree with N+2 zeros), and the annihilator has dimension N. QED. `planes11.py` confirms this, dim Q_1(U) = 4 and U != <p,Jp> over Q for all 2 <= a < n <= 14.

For all polynomials I_jA = I_(j+1) and I_jC = X I_j-j I_(j+1). So no index range has to be watched. **(R2)** *If w, wA are in W, wC = Xw-m wA, m != 0, and (wA)C = X wA-m'wA^2, there is a contradiction:* both last stages have the node X, so (N) fails for w at la(wA).

*D < k.* (T1), (T2): D is k-1 or k-2, d <= 2, N >= 8. Let ep act as s^k, T = la(ep), c the node at T, and let g_i act as I_(i+2)(X) on V_k, 0 <= i <= N-1; g_i is in W for i <= N-2, and for these i

    g_iA = g_(i+1)+nu_i ep,   g_iC = X g_i-(i+2)g_(i+1)+(k+1)nu_i ep.

If g_0 and g_1 were both above T, (N) would give 2 = 0. So la(g_i) <= T for i >= 1. Write g_i = gh_i-ka_i ep, gh_i < ep. Then nu_i = ka_(i+1) and (k+3+i)ka_(i+1) = (X-c)ka_i for 1 <= i <= N-2. If c = X or ka_1 = 0, then ka_i = 0 for i >= 2, and (R2) applies to g_2. So c != X, and all ka_i != 0, i <= N-1.
- *D = k-1.* Above T there are at most g_0 and u_1. So the last two stages of Z_(T-1) = <gh_j, ..., gh_(N-1)>, j <= 1, are the fourth and fifth from the end at most, and they are not alpha. W cap Z_(T-1) is the kernel of ka on <gh_j, ..., gh_(N-2)>. An entry e there has e(gh_(i+1)) = r ka_i for i > j (for the first two entries).
 If r = 0 for both, they span <gh_j*, gh_(j+1)*>, on which C is not diagonalizable (coefficient -(j+2)). If r != 0, r = 1, let c1 be the node: -(i+2+si)ka_i = (c1-X)ka_(i-1) for j+2 <= i <= N-2, and with (k+2+i)ka_i = (X-c)ka_(i-1) this gives (k-si)ka_i = (c1-c)ka_(i-1). The quotient ka_i/ka_(i-1) is not constant, so c1 = c.
 But g_i(C-c) = (X-c)gh_i-(i+2)gh_(i+1) is 0 at nodes c, and e of it is (X-c)ka_(i-1)-(i+2)ka_i = k ka_i != 0. Contradiction.
- *D = k-2.* ep is in W, ze = epA, epC = c ep+k ze, ze is 0 at c-nodes, so its last stage has a node c' != c. gh_iA = gh_(i+1)+ka_i ze, gh_iC = X gh_i-(i+2)gh_(i+1)+k ka_i ze. gh_1 and gh_2 are not both above ze (both would have the node X, and 3 != 0). So gh_i <= ze for i >= 2; gh_i = gg_i-ka'_i ze, gg_i < ze; ka'_(i+1) = ka_i, and (k+2+i)ka'_(i+1) = (X-c')ka'_i.
 For i = 3: (k+5)ka_3 = (X-c')ka_2. But (k+5)ka_3 = (X-c)ka_2. So ka_2 = 0. Contradiction. QED

*D = k:* the proof in 5.2 with be = -2. Then g <= 1 in Lemma 4, so at most three entries instead of four.

## 4. Programs

- **`cases11.py` [X].** Largest k = 13. Controls: with 12 rows in place of 11 it gives 14, without Lemma 5 it gives 15, with two beta 9 (as in [G10]).
- **`bounds11.py` [X].** Imports nothing from the repository. N(g,h) from the statements of [S2]: 13, 18, 23, 28 for (2,2) to (2,5), 25 for (3,2). Equal to the log of `count11.py` at all 83 orders, without and with Theorem 1.
 *Which k may be used:* p = 2q: columns up to degree q, rows up to q-1; p = 2q+1: both up to q. A pair of steps from k to k+2 has k+2 <= q, so 2(k+1) <= p-2. The growth 2, 3 at k = 13 is first used for d_15, and the first better bound is at order 32. Since N(2,3) = 18, Theorem 1 is new only for 13 <= k <= 18.
- **`rows11.cpp` [M]** (P = 5, 7). Lemmas 2 and 3 in an abstract model: diagonal C, A strictly lowering and injective, (Q6) for rho rows. For each node the new rho rows are the solutions of a linear system. Random prefixes, then a search of the tails.

| prefix (A alpha, B beta, R rho) | largest number of rows | bound |
|---|---|---|
| AABB | 7 | 7 ([G10], Lemma 6) |
| AABRB, ABRAB | 6 | 6 (Lemma 2) |
| AABBB, AABBRB, AABRBB | 8, 9, 9 | 11 (Lemma 3) |
| AABBRRB, AABBRRRB, AABRBRB | 10 | 11 |
| AABB, A not injective (control) | 14 (limit of the program) | |

 Lemma 2 is attained. Eleven rows were never reached, so the model does not show that Lemma 3 is sharp. Some searches were cut off (numbers in the log), and the samples are small.
- **`ends11.cpp` [M]** (P = 31, 37). The entries from the last stage down for all cases of Section 5, including 5.3, which the notes did not test. Largest rank on W before an alpha: D = k: 4, 5, 5, 3 for r = 0, 1, 2, 3 (3, 4, 4, 2 for be = -2); D = k-1: 4; D = k-2: 5. Seven are needed. For l and nu_i random and structured samples, not all. *Control:* for eight rows, r = 1, be = 0, the full rank 6 is found.
- **`example8own.py` [X].** Eight explicit stages (strictly lower triangular A, diagonal C) for ka = 1, 2/3, -5. Independence on V_k for every k >= 8 [P]: a relation, restricted to the degrees 2..k, is a polynomial of degree <= 6 with k-1 >= 7 zeros. {w in W: wA, wC in W} has dimension 3, so at least three beta are needed, as the notes say.

## 5. Not checked

- Quoted [Q], not proved again: Lemmas 1 to 5 of [G10] with the repair of Lemma 4 (ii), Lemma 6 of [G10] with (4.3), the exclusion of growth 2, 2 from k = 9 on, [S2] except Lemma 4, (F1), (F2), lem:two, d_9 >= 14, the starting values at degree 5 (7 for rows without an end column), `superlinear/PROOF.md`. Lemma 1 of [G9] was read, and Lemma 3 (b) there is not used.
- Section 8 of the notes (open questions, conditional bounds).
- `flags.py` and `count11.py` were not run again; their logs were compared with my own programs.
- No stored method was tested (Theorem 1 needs p >= 28).

## 6. How to reproduce

Laptop, one thread, each run under one minute. Build the C++ programs outside the repository (`clang++ -O2 -std=c++17`).

    python3 -B planes11.py;  python3 -B cases11.py;  python3 -B example8own.py      logs of the same names
    python3 -B bounds11.py ../../growth11/logs/count11.log                          logs/bounds11.log
    ./rows11 P PREFIX SAMPLES SEED MAXTRY [noinj]                                   logs/rows11.log (parameters in each line)
    ./ends11 P MODE R BETA SAMPLES SEED [rows]                                      logs/ends11.log; 12000 samples, seed r+1 (mode K), 10 MODE+d (modes 1, 2), 1 (last two lines)

`rows11` stops after 14 s of processor time, so the number of samples depends on the machine.
