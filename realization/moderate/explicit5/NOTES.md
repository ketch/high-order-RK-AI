# Explicit methods of orders 24 to 27 with 66, 73, 78, 85 stages; work on orders 23 and 28 to 32

Date: 2026-12-08. Continues `../explicit4/NOTES.md` (E4) and `../explicit3/NOTES.md` (E3). Work in progress. Numerical; nothing is certified; not checked by anyone else.

**Current status (2026-12-12):** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`. "Work in progress" and the jobs described here as running are the state of 2026-12-08. The series continues to `../explicit32/NOTES.md` (2026-12-10) and then `../../diag32/`, `../../explicit33/` and `../../explicit34/` (2026-12-11/12; FINDINGS 193, 203, 219).

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.
BUILD = `../../nonlinear/build/NOTES.md`.

## 1. Notation (as in E4)

P_j: polynomials of degree <= j. J: integral from 0. E_x: evaluation at x. I_x = E_x J. Order p = K+e+3; K: front of the first part (dense order K+1); e: front of the second part.
A(j): functionals on P_j that belong to rows of order >= j. U(j): polynomials in P_j killed by A(j); u_j = dim U(j). A stage of order H with functional g and node y needs g(Jf) = 0 and g((t-y)f) = 0 for f in U(H-1).
*Seed q*: method of order q, with M(q) = 19, 22, 25, 28, 31 stages for q = 12, ..., 16, followed by its endpoint. *Marks* x_1..x_w: stages of the first part with functional E_x and order K+1. *Chain*: the last stages of the second part, functionals psi_k = psi p_k, p_k = product of (t-x_u), u > k, so psi_(k-1) = psi_k (t-x_k).
w: u_K just before the marks, or u_e just before the chain. l: u_(K-1) or u_(e-1) at the same moment. **l = 0 with as many top stages as u_(K-1) is called tight, more stages loose; l = 1 is new here.**
total = X1(K) + K + R0(e); X1(K), R0(e): stages before the marks, before the chain.

## 2. Results [N]

| order | before | here | K, e | X1, R0 | file in `methods/` | `forest_random.py` through p; at p+1 | `series_test_own.py` through p |
|---|---|---|---|---|---|---|---|
| 24 | 67 (E3) | **66** | 10, 11 | 26, 30 | `erk24_66_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.6e-71; 0.039 | 1.3e-71 |
| 25 | 74 (E3) | **73** | 11, 11 | 32, 30 | `erk25_73_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 4.0e-64; 3.4e-7 | 7.3e-59 |
| 26 | 79 (E3) | **78** | 11, 12 | 32, 35 | `erk26_78_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 9.3e-60; 5.5e-5 | 5.4e-54 |
| 27 | 86 (E4) | **85** | 13, 11 | 42, 30 | `erk27_85_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 9.8e-58; 2.0e-6 | 7.4e-54 |

Coefficients are large: max abs a = 5.8e7, 8.0e9, 2.6e15, 1.0e16, max abs b = 21, 2.4e6, 1.6e6, 1.5e4 at orders 24 to 27; not optimized.
80 digits are stored. No existence proofs. First parts and seeds are those of E3.

## 3. Tight second parts: the admissible branch [P, short argument]

Top level: W_(n-1), ..., W_0 with W_k = psi_k J + (combination of psi_i J, psi_i, 1 <= i < k, and psi_0), W_0 = psi_0, in this order. In the tight case U(e-1) has two elements before W_1 and one element f before W_0. W_0 has the node s.
The polynomials Jf and (t-s)f are killed by psi_0 and by psi_1 J. From (t-x_1)Jf = J((t-s)f) + J(Jf) + (s-x_1)Jf and psi_0 = psi_1(t-x_1) follows
**(s-x_1) psi_1(Jf) = 0.**
*Branch B,* s = x_1: the first chain stage has the node of the stage W_0, and its multiplication row is the row of W_0 itself, which does not vanish there. Not admissible.
*Branch A,* psi_1(Jf) = 0: since W_1 = psi_1 J + c psi_0 kills f and psi_0(f) is not 0, c = 0. So W_1 = psi_1 J, W_0 = psi_0. Then psi_1 J((t-y)v) = psi_0(Jv) + (x_1-y) psi_1(Jv) - psi_1(JJv) gives the node of W_1, and s = psi_0(tf)/psi_0(f).
**What remains of both stages:** psi_1 J J = 0 on the two elements, and psi_0(Jf) = 0: three equations without any new unknown.
A least-squares iteration on the original equations sees the product (s-x_1) psi_1(Jf) and a coefficient c that has to vanish. `sp5.jl` uses branch A.
*Validation:* order 23, e = 10 (a tight case, known): E4's `sp.jl` 1 solution in 1,500 starts (the tight structure of E4 was therefore correct, but slow), `sp5.jl` 1 solution in the first 23 starts. Order 24: 1 in 734; order 25: 2 in 1,400.

## 4. First parts: a bound on w for real methods [P]

**Proposition.** In a real first part with a seed of order q >= K+1, w <= K - q/2 (besides w <= (K-2)/2 from E3).
*Proof.* Let u, not 0, be the last element of U(K), left after w-1 marks. It is killed by E_0, E_1 and by the moments of t^i over [0,1], i = 0..q-1-K. So Ju has double zeros at 0, 1, x_1, ..., x_(w-1), a zero at x_w, and the integral of t^j Ju over [0,1] is 0 for j = 0..q-K-2. Hence Ju = W^2 g with W = t(t-1)(t-x_1)...(t-x_(w-1)) and deg g <= K-2w-1. If deg g <= q-K-2, the integral of W^2 g^2 is 0, a contradiction. So K-2w-1 >= q-K-1. QED

*Consequences.* For even q and r = K - q/2: w <= r, so a first part has at least M(q)+1+r(r-1)/2+(r-w) stages before the marks within this scheme [H: the scheme fills the levels one after the other], and U(K-1) must be complete before the marks.
*Excluded:* K = 12 from the seed of order 15 (28 stages, v = 7, no quadratic conditions) with free stages 9, 10 (2), 11 (2), then T_3, T_2, T_1, w = 5. It would have X1 = 37 with a surplus of 6 in the count of equations. About 4,000 starts in three versions of the solver (T_1 and T_2 without further terms, which is forced there) gave no zero; the proposition explains this (w <= 4.5).
So X1(12) = 37 needs the seed of order 14 and quadratic conditions.

**Stages with no parameter** (u_H = 2u_(H-1)). The nodes are the roots of a determinant of degree u_(H-1). Roots 0 and 1 are always present (functionals f'(0), f'(1)), and so is the node of the last stage of order H-1 (E3, identity for repeated nodes). All three are inadmissible. With u_(H-1) = 4 exactly one further root is left, and it is real [N, `pencil.jl`, seeds 13 and 15, four random cases each]. With u_(H-1) <= 3 there is none. Directly after a seed there are only the roots 0 and 1.

## 5. Quadratic conditions: false zeros of the earlier solver and their causes

Notation of E4, Section 2: t_i, ta_a: error profiles of the live stages; a row of order H >= 2v has to satisfy r(t_i t_k) = 0, and for H = 2v+1 also r(t_i ta_a) = 0. For a new stage with node y, functional g and entries m of the old stages, its own profile value is T_i = m t_i/z, z = g(1) + sum m.
What E4's program converged to for K = 11, 12 [N, `DIAG=1`], and why [P, short arguments]:
1. *Division by the norm of the row.* If two nodes approach each other, the entries grow without bound and the quotient tends to 0. The quadratic sums themselves stay finite. Factor z/sqrt(z^2+1) instead (`fp5.jl`). Known case K = 10: 25 solutions in about 3,100 starts, before 6 in 4,200.
2. *Multiplication by z.* z r(t_i t_k) = z S_ik + S_i S_k also vanishes for z = 0, S_i = 0: for two profiles these are three conditions, as many as the true ones. Remedy (`fp6.jl`): T_i are unknowns, with the equations sum m (t_i - T_i) = g(1) T_i and sum m (t_i - T_i)(t_k - T_k) = -g(1) T_i T_k. They have no pole at z = 0 and stay regular when nodes coincide.
3. *One-parameter stages.* The first stage of each level has only its node y as a parameter. For y = 0 or 1 its functional is f'(0) or f'(1), its row is (-1, 1)/y on two stages without errors, and all quadratic sums vanish. Once this functional is available, it is also the only functional of the first stage of every later level, for any node, with z = 0. Remedy: the equations of these stages are divided by the product of y(1-y) over all first stages so far.
4. *Nodes tending to infinity* (with z tending to 0). Steps to |y-1/2| > 1.6 are rejected.

## 6. Second parts with l = 1 [P, short derivation, not checked; counts H]

One element f of U(e-1) is left before the chain, one top stage fewer than in the tight case; w grows by one. f, tf, Jf are in U(e). The chain conditions give psi_0, psi_0 t, psi_0 J, psi_1 J, psi_1 J J, psi_2 J, psi_2 J J, psi_3 J J = 0 on f (use psi_(k-1) = psi_k(t-x_k) and tJf = J(tf) + J^2 f; x_1 and x_2 are different).
Top stages ..., W_3, W_2, W_1, W_0; y_k: node of W_k. W_2 kills f, so it has no term psi_1. If y_0 differs from x_1 and x_2, then W_1 = psi_1 J, W_2 = psi_2 J + a psi_1 J with **1 + a(y_1 - x_2) = 0,** and the nodes y_0, y_1, y_2 follow. Remaining equations: W_2 J = 0 on four elements, psi_1 J J = 0 on three, psi_0 J = 0 on two, psi_0(tf) = 0, and the equation for a (`sp7.jl`, `L1=1`).
*Counts.* e = 13, seed 14, orders 9, 10 (2), 11 (3), 12 (4), then W_3..W_0: w = 7, R0 = 40; e = 14, seed 16, the same with orders raised by one: R0 = 46; e = 12, seed 12: R0 = 34. Surplus 6 for I = 8. They would give 95, 101 and 89 stages at orders 29, 30, 28.
*Conditions on d, a, x_1..x_I alone.* P_e, cut by psi_0..psi_k and psi_1 J..psi_(k+1) J, has to contain w-k elements killed by the seed's rows of order e. For the tight case this gives 2+1 = 3 conditions, for l = 1 it gives 4+3+2+1 = 10 conditions in I+2 = 10 unknowns (K = 13, fixed marks; the marks of K = 13 also have free parameters). `topscan.jl` solves them separately.

## 7. Counts from all seeds [H] (`count5.py`, `logs/count5.log`)

A stage of order H has u_H - 2u_(H-1) + u_(H-2) parameters; 0 is allowed only if u_(H-2) = 0 and u_(H-1) >= 4 (Section 4). The levels need not be filled with the least number of stages: **one additional stage at level K-1 can replace one at level K, and then all linear equations of the marks can be solved by the coefficients of T_k.**
"9^1 10^2" means one stage of order 9 and two of order 10. "quad": number of quadratic conditions, already subtracted from the surplus.

| K | X1 | seed | w | orders | quad | surplus | state |
|---|---|---|---|---|---|---|---|
| 11 | 32 | 14 | 4 | 9^1 10^2 11^3 | 0 | 4 | E3 |
| 11 | **31** | 12 | 4 | 8^1 9^2 10^3 11^5 | 13 | 6 | open |
| 12 | 38 | 15 | 4 | 9^1 10^2 11^2 12^4 | 0 | 12 | not tried |
| 12 | **37** | 14 | 4 | 9^1 10^2 11^3 12^5 | 15 | 4 | open (E4's structure) |
| 12 | **37** | 14 | 5 | 9^1 10^2 11^4 12^4 | 12 | 10 | open; better structure |
| 13 | 42 | 16 | 5 | 10^1 11^2 12^3 13^4 | 0 | 10 | E4 |
| 13 | 42 | 15 | 5 | 9^1 10^2 11^2 12^3 13^5 | 0 | 16 | not tried |
| 14 | **47** | 16 | 6 | 10^1 11^2 12^3 13^4 14^5 | 15 | 5 | not tried |
| 14 | **48** | 16 | 6 | 10^1 11^2 12^3 13^5 14^5 | 15 | 20 | not tried |

The seed of order 13 (22 stages) has v = 5, one profile at h^5 and one new one at h^6 [N, `prof.py`]; it gives no gain.

| e | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---|---|---|---|---|---|---|
| R0 before | 22 | 26 | 31 | 36 | 42 | 48 | |
| R0, tight | 22 | 26 | **30** | 35 | 41 | 47 | 53 |
| R0, l = 1 (Section 6) | | | | 34 | 40 | 46 | 52 |

Reflection of a seed changes nothing in these counts: the functionals depend only on its order.

Totals with these numbers: 26 with 78 (K 11, e 12 tight), 28 with 90 (13, 12 tight), 29 with 96, 30 with 102 (tight), 31 with 47+14+47 = 108 (both open); with X1(11) = 31: 72 and 77 at orders 25, 26; with X1(12) = 37: 84 at order 27.

**End I alpha with l = 1** [H] (`countI5.py`, `logs/countI5.log`): e = 9: R0 = 21 (reached in `../explicit17to21`); **e = 10: R0 = 25,** orders 7^2 8^4 9^4 10^4, w = 6, l = 1, surplus 8 for I = 6. It would give order 23 with 26+10+25 = 61 stages (known: 62). Conditions on d, a, x alone: 3+2+1 = 6 in 8 unknowns. For e = 11 no gain with I = 6.

## 8. State, failures, next steps

*l = 1 with the seed of order 16, e = 14, K = 13* (order 30 with 101 stages): the ten conditions on d, a, x_1..x_8 alone had no zero in 976 starts (best 4e-4) for the two stored sets of marks. Other marks of K = 13 were not tried. The solver of these conditions works in the tight case (e = 12, K = 11: at least 5 zeros in the first 196 starts).
*Tight second parts, e = 12, 13, 14 with K = 13* (orders 28, 29, 30 with 90, 96, 102 stages): `sp5.jl` with the default patience (`PAT=12`): about 4,000, 1,000 and 500 starts, none; with `PAT=40` about 500 starts each, none. The same solver found order 26 (e = 12, K = 11) at start 65 with `PAT=40 IT=500`, after about 4,500 starts without success with `PAT=12`.
*K = 11, 12 with quadratic conditions:* no admissible zero yet; `fp6.jl` accepted rows that were not solved. `fpq.jl` solves row after row and gives up early.

**Running on the workstation, folder `rk_explicit5`** (PIDs in `pids.txt` there; all stop by themselves):
- `logs/A28a, A28b, A29c, A29d, A30c .search.log` (at most 6 h): `pipe2.sh`, search, then high precision, tableau and both tests; results in `methods/` and `logs/{series,forest}_erk*_A*.log` there.
- `f12a.log` (53), `f11a.log` (30), `f10a.log` (28, validation): `fpq.jl`; solutions in `f12.jsonl`, `f11.jsonl`, `f10.jsonl`; continue with `fp6hp.jl`, `fbuild.py`, `mkmarks.py`.
- `i22b.log` (25): validation of `sp7.jl` with the end I alpha on a known case (order 22 with 57 stages); `i23b.log` (27): order 23 with 61 stages; `topI23.log`, `topI24.log` (28).

**Next steps.** 1. Read these logs. 2. First part K = 12 with X1 = 37 in the structure 9^1 10^2 11^4 12^4 (order 27 with 84), K = 11 with X1 = 31 (orders 25, 26 with 72, 77). 3. K = 14: `fpq.jl 16 14 10,11,11,12,12,12,13,13,13,13,13 5 data/pr_s31_p16_first.txt 7 2` (X1 = 48), then orders 31 and 32.

## 9. Files and commands

*New:* `sp5.jl, sp5hp.jl` (tight second parts, Section 3), `sp6.jl, sp6hp.jl` (the same with another elimination; no advantage seen), `sp7.jl, sp7hp.jl` (adds l = 1 and the end I alpha), `topscan.jl`, `fp5.jl, fp6.jl, fp6hp.jl, fpq.jl, stg.jl` (first parts, Sections 4 and 5), `pencil.jl`, `count5.py, countI5.py`, `pipe2.sh, sync.sh`. *Copied from `../explicit4`, unchanged:* all other programs (not stored here again; copy them into this folder before running anything, and the seeds `data/s*_p*.txt` from `../explicit4/data`); `build_ia.py` from `../explicit17to21` (the opening in `sp7.jl` is also from there, `ia.jl`).

    julia sp5.jl 12 11 10 8,9,9,10,10,10 4 marks.txt 1000000 1 w11a.jsonl 300                              # order 24; data/s24_66.jsonl
    julia sp5hp.jl data/s24_66.jsonl 1 data/s24_66_1.json data/k10_B2.json
    python3 build4.py data/s24_66_1.json data/k10_B2q.json ../../../search/solutions/s19_p12_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk24_66_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    julia sp5.jl 12 11 11 8,9,9,10,10,10 4 marks.txt 1000000 1 w11b.jsonl 300                              # order 25; data/s25_73.jsonl, line 2; first part data/k11_A1.json
    python3 build4.py data/s25_73_2.json data/k11_A1.json ../../../search/solutions/s25_p14_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk25_73_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    PAT=40 IT=500 julia sp5.jl 12 12 11 8,9,9,10,10,10,11,11,11,11 5 marks.txt 1000000 11 t26.jsonl 600    # order 26; data/s26_78.jsonl
    python3 build4.py data/s26_78_1.json data/k11_A1.json ../../../search/solutions/s25_p14_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk26_78_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    julia sp5.jl 12 11 13 8,9,9,10,10,10 4 data/marks13_A1.txt 1000000 2 t27.jsonl 3000                    # order 27; data/s27_85.jsonl
    python3 build4.py data/s27_85_1.json data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk27_85_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    bash test_both.sh erk24_66_a 66 24; python3 summ.py erk24_66_a 24

`data/k10_B2q.json` is `k10_B2.json` with the entries q and w added. **To commit:** everything except `tmp/` and `__pycache__/`.
