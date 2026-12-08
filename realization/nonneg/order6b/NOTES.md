# Order 6 with nonnegative coefficients: nine stages are impossible

2026-12-08. Checked independently in `../../checks/nonneg_order6b/CHECK.md` (no error that affects a statement). Labels: **[P]** proved by hand, **[X]** computed exactly, **[I]** proved with inequalities verified in interval arithmetic with outward rounding, **[N]** numerical, **[Q]** quoted.
Continues `../order6/NOTES.md` (below: "the notes") and `../../checks/nonneg_order6/CHECK.md` ("the check"). Notation as in the notes.

| | Statement | Label |
|---|---|---|
| Thm 1 | No explicit method of order 6 with A >= 0, b >= 0 has 9 stages | I, uses Prop. 11 of the notes [Q, checked] |
| Cor 2 | **s_+(6) = 10** | I, upper bound Q (`../construct/methods/s10_p6_certified.txt`), s_+(6) >= 9 Q (checked) |

| Pattern of Prop. 11 | Excluded by | Label |
|---|---|---|
| I | Section 2: confirms the check | P, with x2 > 9x1/4 [I here, X in the check] |
| IIa, IIb, IIc | Section 4: confirms the check with another program and another kind of certificate | I |
| IIIa, IIIb | Section 3, new | I |

No case is open.

## 1. Conditions that are used

U_0 = {x1 < x2 < x3} (names of stages and of nodes), R = {eps, mu, nu} in this order of nodes and of stages, S1 = {2,o}, both with node g. f is the stage with node eps and the first stage of W = U_0 + R.
Rows of U_0 use only stages of W. In this section "row i uses node c_k" refers to k >= 2. beta = bA. w = 1/x3.

(a) On U_0: Ac = c^2/2, Ac^2 = c^3/3 (u = 0 because b C^j u = 0, j <= 2, and the three nodes are different).
(b) b A c^3 = 1/20, b C A c^3 = 1/24, b A c^4 = 1/30.
(c) On R: Ac = c^2/2; y = Az and u = Ac^2-c^3/3 satisfy beta y = beta C y = beta u = beta C u = 0 and vanish on U_0. So beta_i y_i and beta_i u_i on (eps, mu, nu) are multiples of (-(nu-mu), nu-eps, -(mu-eps)), and u = theta y.
(d) beta v = 0, v = Ac^3-c^4/4.

The conditions gamma y = 0, beta'y = 0, the bounds (sum of a row) <= c_i, and the number z_o are **not** needed.
The nodes x1, x2 and the weights b_i are functions of w (`identities.py` [X]):
x1+x2 = A/D, x1 x2 = B/(5D), D = 3w^2-12w+10, A = 4w^2-15w+12, B = 6w^2-20w+15, int_0^1 t(t-x1)(t-x2)dt = w^2/(60D).

## 2. Bounds

From the notes (all checked): eps <= 2x1/3, 2eps < mu < x2, w <= 10/(5+sqrt15) < 1.1271, and the row x3 uses a node > x2; this can only be nu, so nu > x2 and nu comes before x3. `verify facts` verifies again [I]: x2 > 9x1/4, (x2-m_2)(m_2-x1) > K2 (this gives mu < x2), K3 > (x2-m_3)m_3 (this gives nu > x2), b_i > 0.

**Bound for nu.** If theta < 0, y_nu < 0 (patterns II, III): the stages of S1 in the row nu have sum of a_k c_k^2 equal to g^2 s, s = a_2 + a_o, and (Ac^2)_nu = nu^3/3 + theta y_nu > nu^3/3. So nu <= (3/2) max(g, nodes of W before nu).
In II, g <= 3eps/2 < mu. In III, g <= 9eps/4 = 3x1/2 < 2x2/3, while nu > x2, so g is not the maximum.
Stages of W before nu have nodes <= x2 (x3 comes later). So nu <= 3x2/2. The row x3 has mean 2x3/3 and uses nodes <= 3x2/2, so x3 <= 9x2/4. This fails for w <= 0.52 (`verify facts`). So **0.52 < w < 1.1271 in II and III**, and there is no limit x3 -> infinity to treat.

**Pattern I [P].** o = 3 uses only stage 2: n_2 = 2g/3, theta = -2/3, and n_o = g + 2z_o/(3g) <= 4g/3, since z_o <= g^2/2. The row f has mean 2eps/3 of the effective nodes 2g/3 and n_o > g, so g <= eps. The row mu uses effective nodes <= max(4eps/3, p) = 3eps/2, so mu <= 9eps/4. The row nu uses effective nodes <= 9eps/4, so nu <= 27eps/8 = 9x1/4 < x2. Contradiction to nu > x2. This is the argument of the check; it is correct.

## 3. Patterns III

p = x1 = 3eps/2 uses only f. f uses only stages 1 and 2: a_f2 = eps^2/(2g), so y_f = -eps^2 g/4, theta = 4eps/(3g)-2, v_f = (eps^2/2)(g^2-eps^2/2), v_1 = -x1^4/36. (b) gives b_i v_i proportional to 1/prod(x_i-x_k), so v_2, v_3 are functions of w.
The row x2 (mean 2x2/3) uses in IIIa only eps, x1, mu, and x1 < 2x2/3: so mu >= 2x2/3. In IIIb, x2 < nu <= 3mu/2 gives the same.
eps <= g <= 9eps/4 (Lemma 10 for the row o, which uses effective nodes 2eps/3, eps, 3eps/2).

**Parameters:** w, mu = x2(2+m)/3, nu = x2(1+n/2), g = eps(1+5t/4), with w in [0.52,1.1271], m, n, t in [0,1]; in IIIb also n <= m.
The two stages 2, o have the same node, so in the rows mu, nu only their sum counts; call it S, with node g. This removes z_o.

**Variables, all >= 0:**
X_ik = b_i a_ik c_k for i = x2, x3; Z_ik = beta_i a_ik c_k for i = mu, nu (Z_iS = beta_i (a_i2+a_io) g); Y = beta_f |y_f|/(nu-mu).
B_k = beta_k c_k = sum_i X_ik (for k = f also the known term X_1f = b_1 x1^2/2).

**For fixed parameters the conditions are linear:**
1. rows i = x2, x3: sum X_ik = b_i x_i^2/2, sum X_ik c_k = b_i x_i^3/3, sum X_ik c_k^2 = b_i (x_i^4/4+v_i);
2. sum over all i, k of X_ik c_k^3 = 1/30 (with X_1f);
3. rows i = mu, nu: sum Z_ik = B_i c_i/2; sum Z_mu,k c_k = B_mu mu^2/3 - |theta|(nu-eps)Y; sum Z_nu,k c_k = B_nu nu^2/3 + |theta|(mu-eps)Y;
4. Y(nu-mu) = B_f eps g/4;
5. beta v = 0: sum over U_0 of (B_i/x_i)v_i + B_f (eps/2)(g^2-eps^2/2) + sum_k (Z_mu,k + Z_nu,k) c_k^2 - B_mu mu^3/4 - B_nu nu^3/4 = 0;
6. y_nu >= -(a_nu,2+a_nu,o) g^2/2: Z_nu,S g/2 >= (mu-eps)Y.

| Case | row x2 uses | row x3 uses | row nu uses | row mu uses |
|---|---|---|---|---|
| a: IIIa | f x1 mu | f x1 mu x2 nu | S f x1 mu x2 | S f x1 |
| b2: IIIb, l = x3 | f x1 mu nu | f x1 mu nu x2 | S f x1 mu | S f x1 |
| b3: IIIb, l = x2 | f x1 mu nu x3 | f x1 mu nu | S f x1 mu | S f x1 |

**Certificates (Farkas).** A vector L of 14 multipliers (the last one, for 6, >= 0) such that L times each column is >= 0 and L times the right-hand side is < 0 excludes the parameter point. The entries are smooth functions of (w,m,n,t) without poles in the domain (nu = mu is harmless), so one L works on a whole box.
`search.py` covers the domain by boxes, with one L per box from a linear program that asks for validity to first order on a box larger by the factor 1.4. Nothing in `search.py` has to be trusted.
`verify.cpp` covers the domain by its own recursion and verifies the sign of every expression with Taylor's formula of order 2 in interval arithmetic, bisecting where needed.

**Result [I]:** see the table in Section 4. QED for IIIa, IIIb.

*Margin [N].* With equations exact and variables >= -t (variables scaled by the largest entry of their column; their sum is about 0.2), the smallest t found is 0.0019 (a, at w = 0.969, mu/x2 = 0.876, nu/x2 = 1.10), 0.0051 (b2), 0.0034 (b3). In all three g = 9eps/4, the largest value allowed. These are about 1% to 2% of the sum of the variables, at points where the nodes do not merge. So the small numbers of the check (0.00065, 0.0047) came from the scaling, not from a degenerate limit, and no limit had to be treated by hand.

## 4. Patterns II

No stage of U_0 comes before mu. eps <= g <= 3eps/2 and mu/eps <= (3/2) max n_o/eps < 2.676 (rederived; `identities.py` [X]).
All 12 orders of nu, x1, x2, x3 with nu before x3, after f, o, mu (these contain IIa, IIb, IIc). Only the rows of U_0 are used: variables X_ik (i = x1, x2, x3), conditions (a), (b): nine equations.
Parameters: w, eps/x1 in [0,2/3], mu/eps in [2,2.676], nu = x2(1+n/2), n in [0,1]. Boxes with mu > x2 or nu > (3/2) max(nodes of W before nu) are left out.

| Case | leaves | boxes | verified boxes | verdict |
|---|---|---|---|---|
| a (IIIa) | 2436 | 1336147 | 668074 | EXCLUDED |
| b2 (IIIb, l = x3) | 2077 | 507263 | 250360 | EXCLUDED |
| b3 (IIIb, l = x2) | 2297 | 714255 | 352770 | EXCLUDED |
| II0 (mu nu x1 x2 x3) | 4917 | 28723 | 9563 | EXCLUDED |
| II1 (mu nu x1 x3 x2) | 6838 | 34561 | 11441 | EXCLUDED |
| II2 (mu nu x2 x1 x3) | 241 | 3195 | 675 | EXCLUDED |
| II3 (mu nu x2 x3 x1) | 249 | 3539 | 768 | EXCLUDED |
| II4 (mu nu x3 x1 x2) | 6840 | 34553 | 11442 | EXCLUDED |
| II5 (mu nu x3 x2 x1) | 6832 | 34493 | 11430 | EXCLUDED |
| II6 (mu x1 nu x2 x3) | 4917 | 28735 | 9562 | EXCLUDED |
| II7 (mu x1 nu x3 x2) | 6838 | 34561 | 11441 | EXCLUDED |
| II8 (mu x1 x2 nu x3) | 388 | 17227 | 8614 | EXCLUDED |
| II9 (mu x2 nu x1 x3) | 424 | 23141 | 11571 | EXCLUDED |
| II10 (mu x2 nu x3 x1) | 769 | 18435 | 9218 | EXCLUDED |
| II11 (mu x2 x1 nu x3) | 371 | 14405 | 7203 | EXCLUDED |

The check used bounds for means and variances; here the certificates are dual vectors, and b A c^4 = 1/30 is used in addition. Both exclude all 12 orders.

## 5. Controls (`controls.py`, log `controls.log`)

1. *Equations.* Twelve methods of order 6 with nine stages, patterns IIIa, IIIb and coefficients of both signs (four for each case): the variables computed from A, b satisfy the equations 1-5 to 2e-16 [N]. So the linear program is a consequence of the order conditions; only the signs are in question.
2. *Two programs.* The expressions in `verify.cpp` and in `model3.py`, `model2.py` agree at about 40 points for each of the 15 cases (width of the enclosures < 2e-12).
3. *Method with 10 stages.* It has the pattern of IIIa with one more stage in U_0 (order 2, f, p, o, mu, q, nu, q', l; R = three nodes). `model10.py` is the same linear program for any number of stages in U_0 (u, v on U_0 as parameters). For three stages it agrees with `model3.py` (300 points, 2e-13). For the known method all variables are >= 0 and the equations hold to 2e-17. In a slice of four parameters through the method the search never excludes a box that contains it; 5 other points with a solution were kept too, and 54 of 55 points without one were excluded.
4. *Planted solutions.* 42 points, right-hand side changed as little as possible so that the point has a nonnegative solution (relative change from 0.002): all kept by `search.py` and `verify.cpp`; without the change they are excluded.
5. *Relaxed problems.* Without beta v = 0 or without b A c^4 = 1/30 (IIIa), without both (IIIb), or with mu/eps up to 3.4 (II), points with solutions exist, and those found were kept. So IIIa needs both conditions, and II needs the bound for mu.

## 6. What a checker should look at

- Section 2 and the ranges of the parameters in Section 3 (g, mu, nu, w).
- The equations 1-6, best derived again from the order conditions, and the sets of nodes in the table of cases.
- `verify.cpp`: `forms3`, `forms2`, `outside`, `valid`, `cover`. A second verification in other arithmetic can use the same files `cert_*.txt` (one line per box: 4 lower ends, 4 upper ends, multipliers).

## 7. Failed attempts

- Dual vectors with only a small uniform margin: the verification needed too many bisections. Replaced by validity on a larger box.
- First versions of `verify.cpp` (first-order mean value form; b_3 and x1 with cancellation near w = 1.127) were too slow. Replaced by second-order Taylor forms, cancellation-free formulas, and enclosures of the functions of w over 100 parts of each interval.

## 8. Files

| File | Content |
|---|---|
| `model3.py`, `model2.py` | linear programs for III, II (floating point) |
| `search.py` | `python3 search.py case` writes `cert_<case>.txt` (10 s to 20 s); cases a, b2, b3, II0..II11 |
| `verify.cpp` | `g++ -O2 -std=c++17 -ffp-contract=off -o tmp/verify verify.cpp`; `tmp/verify facts`; `tmp/verify case cert_<case>.txt` |
| `verify.log` | results for all cases (a, b2, b3 about half a minute to some minutes, the others a few seconds) |
| `run_II.sh` | makes and verifies the certificates of patterns II |
| `identities.py` | exact identities |
| `controls.py`, `controls.log`, `model10.py` | Section 5: `python3 controls.py signed`, `eval`, `ten`, `plant 1 6`, `relaxed 1` |
| `cert_a.txt`, `cert_b2.txt`, `cert_b3.txt` | certificates for III (1.3 MB) |
| `cert_II*.txt` | certificates for II (11 MB, made again by `run_II.sh`; need not be committed) |
