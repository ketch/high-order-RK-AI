# Explicit methods of orders 18 to 22 with 40, 44, 48, 53, 57 stages: dense first part, end I alpha as second part

Date: 2026-12-08. The author of these notes ran both test programs on all methods of Section 3; nobody else has checked the derivations. Numerical methods. Methods with 40 and 44 stages and real algebraic coefficients at orders 18 and 19, built from the second part of the methods here, exist (FINDINGS 122). The counts at orders 18 to 22 are superseded by 39, 43, 47, 52 and 56 stages (FINDINGS 148, 149, 146, 138, 141).
Labels: [P] proved here (short, not checked); [N] numerical; [Q] quoted; [H] heuristic count.
BUILD = `../../nonlinear/build/NOTES.md`, EXPLICIT3 = `../explicit3/NOTES.md`, O16 = `../../one_more/order16/NOTES.md`, O14 = `../../checks/order14_nonlinear/CHECK.md`.

## 1. Notation

K: front of the first part (dense order K+1). e: front of the second part, which runs in reversed time s, t = 1-d s. p = K+e+3. J: integral from 0. P_k: polynomials of degree <= k.
U(j): polynomials of degree <= j killed by all functionals of rows of order >= j; u_j = dim U(j). Marks: stages of the first part that are evaluations of order K+1, at the nodes a m_i; g: their number, with the node 0.
pi(t): product of (t - mark). psi(f) = integral over [0,1/d] of pi(1-ds) f(s) ds. Chain: I = K+2-g stages of order e+1 with nodes x_1..x_I and functionals psi p_i, p_k = product of (s-x_u) over u > k. w = u_e before the chain. R0: stages of the second part before the chain.
f_k(b) = psi(p_k b), g_k(b) = psi(p_k J b).
Total number of stages = (first part) + I + R0. First parts (EXPLICIT3, `../explicit2`): K = 7, 8, 9, 10, 11 with 18, 22, 26, 30, 36 stages and I = 5, 5, 6, 6, 7.

**End I alpha** (O14, Section 2; unit c = 1): 11 stages, parameter D. v0 = s + E(s^3/6 - s^4/6 + s^5/20), E = -12(D+1), **om = J v0, u = J om.** Afterwards U(5) = <v0>, U(6) = <om, v0, s v0>, U(7) = kernel of nu_11 in sP_6, U(j) = sP_(j-1) for j >= 8.
The nodes r2, r3, x6, x8, x10 of the opening are *hidden*: they do not enter any equation below. Primes: stages of the second part.

## 2. Idea

The second parts of EXPLICIT3 start with a method of order q for linear problems (a seed). With the seed of order 6 and three more stages (11 stages), ten stages have order < 7. The end I alpha also has 11 stages, but only nine have order < 7: its last stage already has order 7.
The first part and Theorem E of BUILD stay the same. The second part only has to satisfy conditions for linear problems, so **there are no tree equations.** Theorem E needs e <= K+1.

## 3. Results [N]

| order | before | here | K, e | first part + I + R0 | file in `methods/` | max abs a, b | all trees (`forest_random.py`): through p; at p+1 | `series_test_own.py`: through p; at p+1 |
|---|---|---|---|---|---|---|---|---|
| 18 | 41 | **40** | 7, 8 | 18+5+17 | `s18_40_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 9.8e8, 2459 | 2.0e-69; 0.03 | 1.8e-70; 2e-5 to 3.9 |
| 19 | 45 | **44** | 8, 8 | 22+5+17 | `s19_44_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 7.9e5, 8.9e4 | 2.2e-70; 4.9e-9 | 1.3e-67; 1.5e-7 to 2.1e-4 |
| 20 | 49 | **48** | 8, 9 | 22+5+21 | `s20_48_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.5e8, 1.0e4 | 6.5e-67; 25 | 1.9e-62; 2.4e5 or more |
| 21 | 54 | **53** | 10, 8 | 30+6+17 | `s21_53_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 8.6e5, 1089 | 9.7e-73; 4.2e-6 | 2.9e-69; 6e-9 to 0.01 |
| 22 | 58 | **57** | 10, 9 | 30+6+21 | `s22_57_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 5.2e9, 1.2e4 | 3.3e-66; 1.4e-9 | 7.7e-61; 7e-9 to 2e-4 |

The numbers are largest relative defects. 80 digits are stored. The solutions are not isolated examples: five more methods of order 18, three of order 21, three of order 20 and two of order 22 were built from other solutions and pass `forest_random.py` on the workstation. They are not stored here.

## 4. e = 8, R0 = 17: orders 18, 19, 21 [P]

Free stages after I alpha: orders 7, 7, 8, 8, 8, 8; w = 4. The stages 12', 13' of order 7 have free nodes w1, w2, which turn out to be hidden. After the four stages of order 8:
 U(8) = <b1, b2, b3, b4>, b1 = J u, b2 = (s-X) u, b3 = s^2 om - sg s om + pp om - th u, b4 arbitrary (O16, Section 7).
The nodes of 15', 16' are the zeros of s^2 - sg s + pp and must be real and different; 17' has the node X; 14' kills om, s om, u, and its node follows.
The chain exists if F_0 = f_0, F_1 = g_1 and F_i = g_i + sum over 0 < k < i of z_ik f_k (i = 2, 3, 4) vanish on U(8).
**Identity:** F_0 = F_1 = 0 on b1, b2 gives (x_1 - X) f_1(b1) = 0, because (s-X) J u = J((s-X)u) + J J u. *Branch A:* f_1(b1) = 0; then F_2(b1) = 0 gives g_2(b1) = 0. *Branch B:* X = x_1, admissible only with one more condition; not used.
Branch A: X from f_0(b2) = 0; z_21 from F_2(b2) = 0; sg, pp, th from F_0, F_1, F_2 on b3 (linear); z_31, z_32 from F_3 on b1, b3; z_41, z_42, z_43 from F_4 on b1, b2, b3. Left are f_0(b1) = f_1(b1) = g_1(b1) = g_2(b1) = 0, F_3(b2) = 0, and: F_0..F_4 are dependent on sP_7 modulo b1, b2, b3 (then b4 is the kernel).

**Reduction to two equations.** p_0 = (s-x_1)p_1 and p_1 = (s-x_2)p_2, so the first four equations are psi(p_1 b1) = psi(s p_1 b1) = 0 and psi(p_2 J b1) = psi(s p_2 J b1) = 0. They do not contain x_1. For given D, d, a (and x_6 if I = 6):
- the last two are linear in the coefficients of the cubic factor of p_2 and leave a line;
- the first two eliminate x_2 and give a quadratic equation on this line;
- x_3, x_4, x_5 are the zeros of the cubic polynomial, in any order.

**So two equations are left, F_3(b2) = 0 and the determinant, for D, d, a, x_1 (and x_6).** `e8r.jl` finds many solutions per minute; the program for the six equations (`e8.jl`) had found one regular zero in 8,000 starts.
*False zeros:* D = -1; X near 0 with a singular Jacobian; a node of the chain going to infinity. A zero is kept if the Jacobian is regular, the nodes are distinct and bounded, and sg^2/4 > pp. Only the build decides.

## 5. e = 9, R0 = 21: orders 20, 22 (and 21) [P]

Free stages: orders 7, 7, 8, 8, 8, 9, 9, 9, 9, 9; w = 4.
**Before the stages of order 9:** U(8) = <u, s u, J u, b3, b> with b3 = (s-a1)(s-a2) om, a1, a2 the nodes of 15', 16', and b arbitrary. A stage of order 9 with functional ph and node y must satisfy ph(J f) = 0 and ph((s-y)f) = 0 for all f in the current U(8). For the first one this gives ph(J u) = ph(J s u) = ph(J^2 u) = 0 and (y-a1)(y-a2) ph(u) = 0, so ph(u) = ph(s u) = 0.

| stage | node | functional |
|---|---|---|
| 17' | y1 = ph(s b3)/ph(b3) | kills u, s u, J u, b |
| 18', 19' | y2, y3 | (1, y, 0, 0) on (u, s u, J u, b) |
| 20' | y4 | (0, 1) on (J u, b) |
| 21' | X | 1 on J u |

(That J u is removed last is a choice; it costs one parameter.) These conditions hold if U(9) = common kernel of the five functionals contains

 J^2 u, (s-X) J u, J b - ka J u, (s-y4) b - ka' J u, (s-y2)(s-y3) u - th J u - sig b.

U(9) has dimension 4, so these five elements are dependent. a1, a2, w1, w2 do not appear: they are hidden, and y1 follows.

**A stage with the node 0 is not possible.** Its multiplication row would have to vanish at stage 1. If all elements of U(9) are O(s^2), then f -> f'(0) is one of the functionals, with the node 0 and the functional f(0) for the multiplication row; its only row is the unit vector of stage 1. So b must have a linear term.
More generally [P, sketch]: let T_k be the polynomials in sP_8 that are O(s^k). If the images of U(8) and T_3 are such that s and J act on the quotient by U(9) + T_3, then the multiplication is 2J there, J is nilpotent, and a node is 0. This excludes the simpler structures that I tried first (three elements as in Section 4 with v0 replaced by om, and a free fourth one): they lead to one or two equations with thousands of zeros, and **every build failed.**

**Equations.** With J^2 u and (s-X)J u instead of b1 and b2, the nodes x_2..x_5 and X, z_21, z_31, z_32 are eliminated as in Section 4, and F_4 = G_0 + zeta G_1 with one free parameter zeta. U(9) is the common kernel of F = (F_0..F_4) in sP_8.
It contains one element e4 = s^2/2 + O(s^3) modulo the first two. Put b* = e4'. Then b = b* + ka u + al s u (J u may be added to b freely).
- *Equation 1:* F(s^2 u), F(s u), F(u), F(J u), F(b*) are dependent.
- *Equation 2:* F(s b*) is in their span.
- Comparison of coefficients gives a cubic equation for one parameter, and then y4, ka, al, y2, y3. y4 must be real, y2 and y3 real and different.

**Two equations in D, d, a, x_1, zeta (and x_6, and the marks for K = 9).** `e9.jl`: 77 candidates for K = 8 and 424 for K = 10 in two runs of at most 240 s on one core (both ended early with an index error that is now corrected). Of nine builds with the final `e9hp.jl`, eight succeeded. Often one of the nodes y2, y3, y4 is small (1e-3), which makes the coefficients large.
In double precision the residuals stop at 1e-8 to 1e-12 for some solutions; `e9hp.jl` therefore uses Newton's method with the Jacobian in 460 bits. A few solutions fail there (no convergence, or the chain equations hold only to 1e-19; the reason was not looked for).

## 6. Counts, and what is not possible in this way [H]

`count2.py`. A free stage of order j has u_j - 2u_(j-1) + u_(j-2) parameters (O16, Section 2). Surplus = number of unknowns minus number of equations. Always: the number of stages of order >= j after I alpha is at least u_j after I alpha (3, 6, 8, 9 for j = 6, 7, 8, 9).
- **e = 8:** at least six free stages, so R0 = 17 is the least with a complete front. R0 = 16 (the front is completed by the chain): surplus -6 for orders 7,7,8,8,8 with w = 5, and -3 (K = 7, 8), -2 (K = 10) for 7,8,8,8,8 with w = 4. So orders 18, 19 with 39, 43 stages are not expected from this structure.
- **w = I is impossible for e = 9, K = 8** with w = 5 [P]. Let v be the element of U(9) with f_0(v) = ... = f_4(v) = 0 and V = J v. Partial integration shows that V is orthogonal on [0,1] to pi P_4 + pi' (q-x_5) P_4 (q = d s, x_5 multiplied by d). For generic nodes this is P_9, so V is the Legendre polynomial of degree 10, which contradicts V(0) = V'(0) = 0. This is why the first search for 48 stages (orders 7,7,8,8,8,8,9,9,9,9) found nothing.
- **e = 9, R0 = 20** (orders 7,8,8,8,9,9,9,9,9; 47, 52, 56 stages at orders 20, 21, 22): see Section 7.
- The rows of `count2.py` for orders 24 to 26 whose sequences skip orders should not be trusted.

## 7. State and next steps

No job is running. (PIDs of all earlier jobs: `pids.txt` in the working copy on the workstation.)

**1. One stage fewer for e = 9: orders 20, 21, 22 with 47, 52, 56 stages.** R0 = 20, orders 7,8,8,8,9,9,9,9,9, w = 4. *Derived on paper only [H, not checked numerically]; no program exists and no search was started.* Surplus about 2 for K = 8 and more for K = 9, 10.
- *12' (order 7, node w).* Then U(6) = <om, z>, U(7) = <om, s om, u, z, s z>, z = (s-w) v0.
- *13' (order 8, node p).* It kills om, s om, s^2 om, u, s u, J u (or p = w). On the quotient of sP_7 by these six, s z and s^2 z are multiples of one class tau, s z = al1 tau, s^2 z = al2 tau, so **p = al2/al1 exists for every w** (so the first stage of order 8 can follow directly on one stage of order 7). U(7) = <om, s om, u, y>, y = (s-p) z.
- *14' (order 8).* If it kills om, its node is 0, which is not possible (Section 5). So its functional is 1 on om and **its node is w or p, equal to that of 12' or 13'.** This is allowed only if its multiplication row vanishes at the stage with the same node: one equation for (D, w), which does not contain hidden parameters of the opening. (`Sys.stage` in `real.py` handles equal nodes and reports "inconsistent" if the equation is violated.)
- *15' (order 8).* It kills u; its node is a zero of a 3 x 3 determinant, one zero of which is p or w again; use the other one.
- Then U(7) = <u, b> and **U(8) = <u, s u, J u, b, s b>, where s b - 2 J b = l1 s u + l0 u + l2 J u** and b has a linear term. b depends only on D (finitely many choices).
- *Stages of order 9.* For every node y there is exactly one functional ph_y that satisfies all conditions of the first stage: on u, s u, s^2 u it is 1, y, y^2; it kills J u, J s u, J^2 u; and ph_y(b) = l1 + l0/y, ph_y(s b) = l1 y + l0, ph_y(s^2 b) = y^2 ph_y(b). Two stages of this kind (y, y') leave U(8) = <J u, J b, b'>, b' = b - l1 u - l0 ((y+y') u - s u)/(y y').
- The element c that is removed last cannot be J u here (U(9) would have dimension 5). Take c = J u + mu J b, perhaps plus a multiple of b'. U(9) contains J c and (s-X) c, so **the elimination of x_2..x_5, X, z_21, z_31, z_32 in Section 5 applies with J u replaced by c.** U(9) = kernel of F_0..F_4, with the parameter zeta.
- *Equations:* ph_y and ph_y' vanish on U(9) (two each, after J c and (s-X) c), and on the remaining two-dimensional quotient of U(8) the matrix of J is nilpotent and triangular together with that of s. Unknowns: D, d, a, x_1, zeta, mu, y, y' (and x_6, marks).
- First step for a successor: compute (D, w) -> p, 14', 15', b numerically and check them with `Sys.stage` after the 11 stages of I alpha. If 14' cannot be built, this structure is dead.

**2. Orders 23 to 26** need e >= 10 (K <= 11). The structure of Section 5 does not extend directly. With w = 4 the number of stages of order e is e-4, and those of order >= e-1 are at least e-1 in number. The obstruction "node 0" of Section 5 must be checked first for every candidate: U(e-1) and U(e) must contain enough elements that are not O(s^3).

**3. Order 18 with 39 stages** needs another structure. Two-ended structure [H, sketch only]: n = 2 + d_8 + dh_8 + 16 - be, be = number of middle stages, d_8 and dh_8 = numbers of stages of order < 8 (besides stage 1) at the left and right end, be(be+1)/2 join equations. With I alpha and three stages of order 7 at the right, dh_8 = 12 and n = 30 + d_8 - be; 39 stages: d_8 = 13, be = 4. The favorable type of the left part has twelve stages with zero weight and one live defect of degree 8; no such opening is known.

**4.** Smaller coefficients were not a goal. Many solutions are available if they are wanted.

## 8. Mistakes

- A count in which the last chain stages were free stages with general functionals gave 36, 39, 42 stages at orders 17, 18, 19. This is enough for linear problems only.
- The 5 x 5 determinant on a fixed complement vanishes if a combination of b1, b2, b3 has degree <= 5 (false zeros at order 19). `e8.jl` now orthonormalizes the complement.
- The stages with the node 0 (Section 5).
- `iaw.jl` is *not validated* (no solution on a case where `ia.jl` found one). Its failures mean nothing.

## 9. Files and commands

The programs that are identical to those in `../explicit3` and `../../checks/tools` are not stored here again; copy them into this folder before running anything. Copied from `../explicit3` (`game.jl` changed: failures of the SVD are caught): `game.jl, gen.jl, genhp.jl, mix.jl, build*.py, first*.py, parts.py, real.py, refine.py, second.py, ...`. `build9.py` contains D. K. Zhang's block (see its header). `forest_random.py`, `series_test_own.py`: copies from `../../checks/tools`.
*Used for the results:* `e8.jl` (equations), `e8r.jl` (two equations, search), `e8hp.jl` (high precision, functionals), `post8.sh`; `e9.jl`, `e9hp.jl`, `post9.sh` (e = 9); `build_ia.py` (tableau, all K), `marks_hp.py` (marks for K = 7, 8 with 135 digits, `data/marksK_i.json`), `count2.py`.
*Earlier general programs:* `ia.jl`, `iahp.jl`, `chain.sh` (they found `methods/t18_41.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), a test with the known number 41), `iaw.jl`, `iawhp.jl`, `chainw.sh`, `chain8.sh`, `job8.sh`. `jl.sh`, `py.sh`: detached jobs on one core.

    julia e8r.jl K SEED SECONDS out.jsonl; ./post8.sh CORE K out.jsonl TAG FIRSTLINE LASTLINE        # K = 7, 8, 10: orders 18, 19, 21
    julia e9.jl K SEED SECONDS out.jsonl;  ./post9.sh CORE K out.jsonl TAG FIRSTLINE LASTLINE        # K = 8, 9, 10: orders 20, 21, 22
    # the steps of post8.sh, post9.sh by hand
    julia e9hp.jl data/m8_3sel.jsonl 5 data/s20_48_m8c5_5.json data/marks8_7.json                    # K = 10: data/k10_B1.json or k10_B2.json; K = 9: -
    python3 build_ia.py data/s20_48_m8c5_5.json - methods/s20_48_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)                               # K = 10: data/k10_B2.json:../../../search/solutions/s19_p12_realization_smallcoef.txt instead of -
    python3 forest_random.py methods/FILE STAGES ORDER;  python3 series_test_own.py methods/FILE STAGES ORDER

Sources: `s18_40_a`: `data/e8_7_2.jsonl` line 1 (found by an earlier version of `e8.jl`), `data/s18_40_a.json`. `s19_44_a`: `data/r8_1sel.jsonl` line 1, `data/s19_44_r1_1.json`. `s21_53_a`: `data/r10_2sel.jsonl` line 3, `data/s21_53_r2s3_3.json`. `s20_48_a`: `data/m8_3sel.jsonl` line 5. `s22_57_a`: `data/m10_3sel.jsonl` line 6, `data/s22_57_m10c6_6.json`. Second parts of the files: the headers name the first part and its seed.

**To commit:** `NOTES.md`, the programs, `methods/s*.txt`, the data files named above, `data/marks*.json`, `data/k10_B*.json`, and the test logs `logs/forest_s*`, `logs/series_s*`. Not `tmp/`, not logs of crashed runs (they contain paths). `methods/t18_41.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) is only a test of the pipeline.
