# Explicit methods of orders 18 to 21 with fewer stages: dense first part, end I alpha as second part

Date: 2026-12-08. Work in progress. Not checked by anyone else. State: Section 6.
Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.
BUILD = `../../nonlinear/build/NOTES.md`, EXPLICIT3 = `../explicit3/NOTES.md`, O15 = `../../one_more/order15/NOTES.md`, O16 = `../../one_more/order16/NOTES.md`, O14 = `../../checks/order14_nonlinear/CHECK.md`.

## 1. Notation

K: front of the first part (dense order K+1). e: front of the second part, which runs in reversed time s, t = 1-d s. p = K+e+3. J: integral from 0.
U(j): polynomials of degree <= j killed by all functionals of rows of order >= j; u_j = dim U(j). Marks: stages of the first part that are evaluations of order K+1; g: their number, with the node 0.
pi(t): product of (t - mark). psi(f) = integral over [0,1/d] of pi(1-ds) f(s) ds. Chain: I = K+2-g stages of order e+1 with nodes x_1..x_I and functionals psi p_i, p_k = product of (s-x_u) over u > k. w = u_e before the chain. R0: stages of the second part before the chain.
f_k(b) = psi(p_k b), g_k(b) = psi(p_k J b).
Total number of stages = (first part) + I + R0. First parts (EXPLICIT3, `../explicit2`): K = 7, 8, 9, 10, 11 with 18, 22, 26, 30, 36 stages and I = 5, 5, 6, 6, 7.

**End I alpha** (O14, Section 2; unit c = 1): 11 stages, parameter D. v0 = s + E(s^3/6 - s^4/6 + s^5/20), E = -12(D+1), om = J v0. Afterwards U(5) = 0, U(6) = <om, v0, s v0>, U(7) = kernel of nu_11 in sP_6, U(j) = sP_(j-1) for j >= 8.
The nodes r2, r3, x6, x8, x10 of the opening are *hidden*: they do not enter any equation below. Primes: stages of the second part.

## 2. Idea

The second parts of EXPLICIT3 start with a method of order q for linear problems (a seed). With the seed of order 6 and three more stages (11 stages), ten stages have order < 7. The end I alpha also has 11 stages, but only nine have order < 7: its last stage already has order 7.
The first part and Theorem E of BUILD stay the same. The second part only has to satisfy conditions for linear problems, so **there are no tree equations.** Theorem E needs e <= K+1.

## 3. Counts [H]

`count2.py`. A free stage of order j has u_j - 2u_(j-1) + u_(j-2) parameters (O16, Section 2). The first stage of order 7 after I alpha has one more, because J v0 = om. The chain has I nodes and w + w(w+1)/2 equations, w <= I.
Surplus = 2 (D, d) + (free scale and marks of the first part) + (parameters of the free stages) + I - w - w(w+1)/2. *Not subtracted in this table:* the relation of O16, Section 7, which costs one parameter in the case e = 8 (Section 4).

| order | known before | stages | K, e | orders of the free stages after I alpha | w | surplus |
|---|---|---|---|---|---|---|
| 17 | 37 | 36 | 7, 7 | 7,7 | 4 | -4 |
| 18 | 41 | **40** | 7, 8 | 7,7,8,8,8,8 | 4 | 3 (2 after Section 4) |
| 19 | 45 | **44** | 8, 8 | the same | 4 | 3 (2) |
| 19 | 45 | 43 | 8, 8 | 7,7,8,8,8 | 5 | -6 |
| 20 | 49 | **48** | 8, 9 | 7,7,8,8,8,8,9,9,9,9 | 5 | 7 |
| 20 | 49 | 47 | 8, 9 | 7,7,8,8,8,9,9,9,9 | 5 | -3 |
| 21 | 54 | **53** | 9, 9 | 7,7,8,8,8,8,9,9,9,9 | 5 | 11 |
| 21 | 54 | 53 | 9, 9 | 7,7,8,8,8,8,8,9,9,9 | 6 | 10 |
| 21 | 54 | 52 | 9, 9 | 7,7,8,8,8,9,9,9,9 | 5 | 1 |
| 22 | 58 | 57 | 10, 9 | 7,7,8,8,8,8,9,9,9,9 | 5 | 8 |

`count2.py` also lists cases that begin with 7,8. There the first stage of order 8 has 0 parameters: for generic nodes no functional exists (I checked by hand that its node must be that of the stage of order 7, with one more condition). Do not trust these rows, nor the rows of orders 24 to 26 whose sequences skip orders.
*A mistake made on the way:* counting the last chain stages as free stages with general functionals gave 36, 39, 42 at orders 17, 18, 19. This is enough for linear problems only; for nonlinear ones these stages must be evaluations.

**Two-ended structure at order 18** [H, sketch only]. n = 2 + d_8 + dh_8 + 16 - be, be = number of middle stages, be(be+1)/2 join equations. I alpha with three stages of order 7: dh_8 = 12, so n = 30 + d_8 - be. 39 stages: d_8 = 13, be = 4.
Let the left part have |Z| zero-weight stages with F_7 in K^Z, and tau = d_8 - |Z| live defects of degree 8. The products of degrees (8,8) and (8,9) give tau(tau+4) - tau(tau-1)/2 tree equations for be = 4: 18, 11, 5 for tau = 3, 2, 1. The right end has about eight hidden parameters.
So (|Z|, tau) = (12,1) is the favorable type. Such a left opening is not known; I did not construct one. Type (10,3), from the opening (10,0) of O16 and three live stages of order 7, has total count about -2. Order 17 with this structure belongs to `../../one_more/order17/`.

## 4. Orders 18 and 19: six equations in eight unknowns (e = 8, w = 4) [P, short derivation, not checked]

The stages 12', 13' of order 7 have free nodes w1, w2, which turn out to be hidden. After the four stages of order 8, with u = J om:
 U(8) = <b1, b2, b3, b4>, b1 = J u, b2 = (s-X) u, b3 = s^2 om - sg s om + pp om - th u, b4 arbitrary (O16, Section 7).
The nodes of 15', 16' are the zeros of s^2 - sg s + pp and must be real and different; 17' has the node X; 14' kills om, s om, u, and its node follows.
The chain exists if F_0 = f_0, F_1 = g_1 and F_i = g_i + sum over 0 < k < i of z_ik f_k (i = 2, 3, 4) vanish on U(8).
**Identity:** F_0 = F_1 = 0 on b1, b2 gives (x_1 - X) f_1(b1) = 0, because (s-X) J u = J((s-X)u) + J J u. *Branch A:* f_1(b1) = 0; then F_2(b1) = 0 gives g_2(b1) = 0. *Branch B:* X = x_1, admissible only with one more condition; not used.
Branch A, elimination: X from f_0(b2) = 0; z_21 from F_2(b2) = 0; sg, pp, th from F_0, F_1, F_2 on b3 (linear); z_31, z_32 from F_3 on b1, b3; z_41, z_42, z_43 from F_4 on b1, b2, b3.
**Equations:** f_0(b1) = g_1(b1) = f_1(b1) = g_2(b1) = 0, F_3(b2) = 0, and F_0..F_4 are dependent on sP_7 (a 5 x 5 determinant on a complement of <b1,b2,b3>; its null vector gives b4).
**Unknowns:** D, d, the scale a of the marks, x_1..x_5. Order 18 and order 19 differ only in the marks.
*False zeros:* D = -1 (b1 and b2 become proportional; F_3(b2) is divided by a power of D+1), X near 0 with a singular Jacobian. A zero is kept if the Jacobian has full rank (ratio of singular values > 1e-7), the nodes are distinct and sg^2/4 > pp.

## 5. Orders 20 and 21 (e = 9)

`ia.jl`: general program. The functionals of the free stages are obtained by projection, so they satisfy their conditions exactly. Remaining equations, in a form that does not depend on bases: with l_i = p_0/(s-x_i), i <= w, normalized, write psi l_i J = sum E_ik psi l_k and psi p_0 = sum c_i psi l_i on U(e); the chain exists if c = 0 and E_ik = 0 for k >= i. `NRM=1` divides E by its norm.
`iaw.jl`: the last three stages of order e get the functionals W1, W2, W3 of EXPLICIT3, Section 4c. Fewer equations.

## 6. State

- **The whole pipeline works [N]:** `ia.jl` found one solution with 41 stages at order 18 in 2,800 starts (surplus 12); `methods/t18_41.txt` was built from it and passes `forest_random.py` (all trees): defects <= 3.3e-67 through order 18, 0.045 at order 19. It only equals the known number 41; it is a test.
- **Order 18 with 40 stages: candidate.** `data/e8_7_2.jsonl` line 1 (D = 1.7078, d = 0.5263, a = 0.7080, second set of marks), smallest singular value 2e-4, refined to 1e-114 and beyond. Line 2 is a false zero (singular).
- **Order 19 with 44 stages: candidate.** `data/e8_8_1.jsonl` line 2 (D = 4.9301, d = 0.9711, a = 0.8062), residual 2e-17, smallest singular value 3e-6, smallest node distance 9e-4. Line 1 is a false zero.
- Order 21 with 53 stages: `ia.jl` about 700 starts, none. Order 20 with 48 stages: not searched.

## 7. Files and commands

Copied from `../explicit3` (`game.jl` changed: failures of the SVD are caught): `game.jl, gen.jl, genhp.jl, mix.jl, build*.py, first*.py, parts.py, real.py, refine.py, second.py, ...`. `build9.py` contains D. K. Zhang's block (see its header). `forest_random.py`, `series_test_own.py`: copies from `../../checks/tools`.
New: `count2.py` (counts), `e8.jl`, `e8hp.jl`, `chain8.sh` (Section 4), `ia.jl`, `iahp.jl`, `chain.sh`, `iaw.jl`, `iawhp.jl`, `chainw.sh` (Section 5), `build_ia.py` (tableau, all K), `marks_hp.py` (marks for K = 7, 8 with 135 digits, `data/marksK_i.json`).

    python3 marks_hp.py 7 0.8895352342 0.3816360099 data/marks7_2.json
    julia e8.jl 7 2 100 data/e8_7_2.jsonl                                    # K, random seed, seconds, output
    julia e8hp.jl data/e8_7_2.jsonl 1 data/s18_40_a.json data/marks7_2.json  # [w1 w2]
    python3 build_ia.py data/s18_40_a.json - methods/s18_40_a.txt            # [random seed for the hidden parameters]
    julia ia.jl 8 7 7,7,7,8,8,8,8 100000 1 data/v41b.jsonl 150;  julia iahp.jl data/v41b.jsonl 1 data/t18_41.json data/marks7_1.json
    python3 forest_random.py methods/FILE STAGES ORDER;  python3 series_test_own.py methods/FILE STAGES ORDER

Line 1 of `data/e8_7_2.jsonl` was found by the version of `e8.jl` that divided F_3(b2) by one power of D+1; now it is two. `jl.sh`, `py.sh`: detached jobs on one core.
