# Better explicit methods of order 13 (22 stages) and order 14 (25 stages)

Date: 2026-12-08. Status: order 14 improved [N], order 13 not improved. The work was stopped and not continued (Section 6), since the user decided on 2026-12-08 that only stage counts matter, not error constants. The supervisor's program verified all 53,272 order conditions of the stored order-14 methods (FINDINGS 80); nothing else here was checked by others. Labels: [N] numerical; [I] certified with ball arithmetic; [P] argument given here; [Q] quoted.
Notation: `../order14_nonlinear2/NOTES.md` (N14), `../order13_nonlinear/NOTES.md` (N13), `../order12_opt/NOTES.md`. Primes: reflected stages.
C_{p+1} = 2-norm over the rooted trees of order p+1 of (b.Phi - 1/gamma)/sigma; E = s C_{p+1}^(1/p). E values of different orders p are not comparable as error predictions.

## 1. State

- **Order 14: a second type of right half (F2, Section 3) gives new methods [N].** C15 is up to about 60 times smaller than for the stored method `small`, or the coefficients are smaller, but not both.
- **Order 13: no better method yet.** Only join points with small left halves are known (Section 4).

| order 14, 25 stages [N] | C15 | max abs a | sum abs b | nodes in | E |
|---|---|---|---|---|---|
| stored `small` (type F4) | 4.97e-6 | 478 | 244 | [0, 1.0064] | 10.45 |
| `small` with stages 2', 3' exchanged, c_2/c_4 and mixings optimized | 3.69e-6 | 431 | 244 | [0, 1.0064] | 10.23 |
| F2, linear solution 120, (u,v) = (0.0172, 0.591) | 8.14e-8 | 17810 | 127 | [0, 1] | 7.79 |
| F2, 120, (0.0574, 1.202) | 1.79e-7 | 8534 | 108 | [0, 1] | 8.24 |
| F2, 120, (1.202, 0.0574) | 1.90e-7 | 8248 | 108 | [0, 1] | 8.28 |
| F2, 122, (0.0302, 0.628) | 2.81e-7 | 3260 | 33.6 | [-0.416, 1] | 8.51 |
| F2, 171, (1.683, 0.777) | 2.65e-6 | **254** | 24.5 | [-0.022, 1] | 9.99 |
| F2, 171, (0.888, 0.145) | 3.69e-6 | 323 | 17.2 | [-0.022, 1] | 10.23 |
| Feagin 14(12), 35 stages [Q] | 1.05e-5 | 1946 | 1.77 | [0, 1] | 15.4 |

All order-14 rows: the conditions of orders <= 14 hold at rounding level in extended precision (column r in `logs/evF2*.txt`). The smallest C15 seen is 5.8e-8, with max abs a = 8e7, so it is useless.
**Stored, 110 digits** (free parameters c_2/c_4 and mixings of (4,5), (6,7) optimized and rounded to 3 decimals; gain in C15 1 to 2%):

| file in `methods/` | C15 | max abs a | sum abs b | nodes in | E | all 53,272 conditions, orders <= 14 |
|---|---|---|---|---|---|---|
| `search/solutions/s25_p14_realization_minerr.txt` | 8.03e-8 | 17810 | 127 | [0, 1] | 7.78 | order 14: 3.5e-103 |
| `search/solutions/s25_p14_realization_medium.txt` | 1.86e-7 | 8248 | 108 | [0, 1] | 8.27 | 6.8e-104 |
| `search/solutions/s25_p14_realization_smallcoef.txt` | 2.59e-6 | 250 | 24.5 | [-0.022, 1] | 9.97 | 5.4e-104 |

Last column: `supervisor_alltrees.py FILE 25 14`, largest |gamma b.Phi - 1| at order 14 (`logs/alltrees_*.txt`, all orders there); order 15 fails (3.6, 0.84, 40 among the first 3000 trees). **No certificate** (Section 6, item 2).

## 2. Order 14, type F4 (the known one) [N]

- `search14.py`: grid in (x8', x6') restricted to one of two partner nodes. All methods of this type contain a fixed left half for each linear solution; its largest entry is 5.8 for solution 29, 21 for 16, 23 for 28, 50 for 27, 60 for 20, and above 230 for all others.
- Nodes allowed in [-0.1, 1.1] for solution 29: only the two known zeros. Solutions 28, 27, 20, 24, 23, 32, 33, 34 (wider nodes): zeros only with max abs a above 1e5, or not evaluated (`logs/z_all.txt`). Solutions 18, 31, 33 were searched on a finer grid; that run was stopped before the rest of its list, so this part is not systematic.
- Exchanging u = c_2'/c and v = c_3'/c gives another method of order 14 with the same weights: the equations depend on the opening only through its weights.
- The three free parameters change C15 by 2% only. So better methods must come from other zeros.

## 3. Order 14, right end F2 over I alpha (new here)

N14 did not search it. v0 = s - b s^2 + (2a/3+b)s^3 - (5a/6+b/3)s^4 + (3a/10)s^5 (unit c), a = mb, b = (12m^3-6m^2-54m+36)/(11m^2-25m+12), and c is a root of a polynomial of degree 6 (`linF2_lib.py`, from `typeA.py` of N14).
*Right half:* D = -v0'(1), z = -v0''(1)-D v0''(0); nu_7 = f'(1)+Df'(0), nu_9 = f''(1)+Df''(0)+zf'(0), nu_8 = (1-x9)f''(1)-x9(Df''(0)+zf'(0)); partners as for F4. Stages 10', 11' have the same node g, from (s-g)h in <v0, sv0, Jv0>, h = J(s^2(s-1)^2).
nu_10 kills JV and (s-g)V, V = <v0,h>; nu_11 kills v0P_2, omP_1, Jom (om = Jv0). Stages 12', 13': nodes are the two roots of w^2 = p1 + w p2. Left half and join as for F4.
Test: with arbitrary hidden parameters all trees of order <= 12 hold at rounding level and order 13 fails, as predicted [N].
*Hidden parameters:* u, v, x6', x9', mixing of (10',11'), mixing of (4',5'). **Reduction:** T_1 = T_2 = 0 at stage 1' gives one equation for x9' alone (independence of x6': to 1e-9 or better [N]) and then b_1, so v = v(u).
The mixing X of (10',11') enters D_ij only as X delta_i delta_j [P], so two equations in (u, x6') remain; then X, then the mixing of (4',5') from S_11 = 0; S_12, S_22 then vanish to 1e-37 or better [N].
*Linear part:* 4000 angles arctan m: 179 solutions (`logs/linsolF2.txt`; most are pairs that differ by exchange of w2, w3). 51 have fixed nodes in [-0.6, 1.6] and left entries below 1e5.
*Zeros* (`searchF2.py`, grid 300 x 500, nodes in [-0.5, 1.5]): 38 zeros, 76 tableaux (`logs/zF2c.txt`, `logs/evF2c.txt`; coarser run: `*F2b*`). The zero of 120 with u = 0.0172 was found by the coarser run only, so **the search misses zeros**.

## 4. Order 13

- `search13.py`: Metropolis walk on the join points. **Join points with all fixed nodes in [0,1] and left entries below 5 are common** (`logs/s13a.log`), so the large left half of the stored method is not forced by the join.
- About 3 join points per second; about 1 in 280 gives a zero of (E): 13 in `logs/z13a.txt`. (H), (M) could not be solved from any of them: the runs stop at merging nodes (limit 2e-4) or without a step. The line `Z` in that file is NOT a method: the order conditions fail by 5.
- `walk13.py`: walks on the set (join, E) = 0. First run, 18 walks from these points: no zero. Second run, 36 walks, from the two zeros and seven points of N13: 198 zeros (`logs/zw13b.txt`, `logs/w13b.log`), smallest max abs a = 1.17e5 (stored method: 1.19e5), so no improvement. They were not sorted into families.
- The staged search ran 16 minutes (3660 join points) and the walks about 20 minutes in all, not the few hours planned. So no new order-13 method was stored, tested or certified.
- `follow13.py` (minimization along a family) was written and never run.

## 5. Convergence tests [N]

Constant steps, equal numbers of function evaluations (up to rounding of the number of steps). Errors with the supervisor's program (45 digits, maximum norm, `logs/convs.log`):

| problem, evaluations | 14 minerr | 14 medium | 14 smallcoef | 14 `small` (old) | Feagin 14 | 13 `first` | 12 balanced | 12 minerr |
|---|---|---|---|---|---|---|---|---|
| Kepler, 475 | 1.3e-8 | 4.6e-9 | 5.3e-9 | 8.3e-9 | 4.5e-2 | 1.3e-9 | 4.2e-11 | 2.1e-11 |
| Kepler, 950 | 1.3e-14 | 3.8e-13 | 4.2e-14 | 1.7e-12 | 1.1e-7 | 1.9e-13 | 1.4e-14 | 5.8e-15 |
| Kepler, 1900 | 3.3e-18 | 2.5e-17 | 2.5e-18 | 5.7e-17 | 3.5e-12 | 2.1e-17 | 4.6e-18 | 4.0e-18 |
| pendulum, 475 | 2.6e-15 | 5.2e-16 | 2.9e-14 | 6.0e-14 | 2.2e-10 | 2.1e-15 | 3.9e-16 | 9.7e-17 |
| pendulum, 950 | 4.5e-20 | 7.5e-20 | 1.1e-18 | 1.6e-18 | 1.2e-14 | 4.8e-19 | 9.1e-20 | 4.0e-20 |
| pendulum, 1900 | 1.1e-24 | 5.2e-24 | 4.0e-23 | 5.1e-23 | 4.0e-19 | 6.3e-23 | 2.2e-23 | 1.2e-23 |
| Lotka-Volterra, 475 | 4.1e-13 | 2.3e-13 | 3.6e-12 | 7.9e-12 | 2.8e-8 | 2.3e-13 | 2.2e-14 | 1.7e-14 |
| Lotka-Volterra, 950 | 6.6e-18 | 9.0e-18 | 2.4e-16 | 4.1e-16 | 1.4e-12 | 2.5e-17 | 4.7e-18 | 4.3e-18 |
| Lotka-Volterra, 1900 | 1.1e-22 | 6.6e-22 | 1.5e-20 | 2.2e-20 | 3.3e-17 | 2.4e-21 | 1.1e-21 | 1.0e-21 |

- **Unfavorable for order 14:** `minerr` is worse than the 19-stage method `minerr` of order 12 in all cases at 475 and 950 evaluations (factor 24 to 620 at 475, 1.1 to 2.2 at 950). At 1900 it is better by 1.2 (Kepler), 11 and 9. So order 14 pays only for errors below about 1e-14 to 1e-20, that is, not in double precision.
- `smallcoef` is worse than the order-12 method `minerr` on the pendulum and Lotka-Volterra problems in all cases of the table.
- Against Feagin's 35-stage method all stored 25-stage methods have much smaller errors in every case of the table; `minerr` by 3e5 to 1e6 at 1900 evaluations.
- `conv.cpp` (copy from `../order12_opt`, its three problems, quadruple precision, up to 15200 evaluations, `logs/convq.log`) agrees: observed order 14 for `minerr` (K 13.95, 13.99; L 13.81). At 15200 evaluations on K: 7.7e-27 (14 minerr), 1.4e-27 (14 smallcoef), 3.6e-25 (12 minerr), 9.2e-22 (Feagin). On L and P the last column is limited by the references (1.7e-32, 2.5e-32).
- The order-12 method `smallcoef` is in the logs. Not tested: double precision, where max abs a = 17810 and sum abs b = 127 will increase rounding errors.

## 6. Next steps

1. Finer scan of the linear part (11003 angles; started and stopped before it wrote anything), then `leftF2.py`, `searchF2.py`, `evalF2.py`; repeat `searchF2.py` with shifted and finer grids, above all for 120, 122, 171.
2. Certificate for F2 (not attempted): `certify.py` of the order-14 check does not apply as it is. `right_polys` and `right_half` must be replaced, with the unknowns m, (w, w') and the second mixing; the conditions of Lemma A for stages 8', 10', 11' need a proof. Until then existence of exact F2 methods is not proved.
3. Right end F1 (type S) over I alpha: not searched.
4. Order 13: more zeros of (E) from good join points; walk through or around merging nodes.

## 7. Files

`norm.cpp`, `norm.py` (error norm; C13 of the three order-12 methods agrees with `../order12_opt`); `search14.py`, `search14_lib.py`, `eval14.py` (F4); `linF2.py`, `linF2_lib.py`, `leftF2.py`, `rhF2_src.py`, `F2.py`, `searchF2.py`, `buildF2.py`, `evalF2.py`, `finishF2.py` (F2); `conv.cpp`; `search13.py`, `walk13.py`, `follow13.py`; `launch.sh`. `logs/`. `tmp/`: scratch, not to be committed (it contains published coefficients and compiled files).

    python3 linF2.py ../order14_nonlinear2 scan -1.5707 1.5707 4000 OUT.npy;  python3 linF2.py ../order14_nonlinear2 solve LINSOL OUT.npy
    python3 leftF2.py LINSOL SELECTED -0.6 1.6 100000;  python3 searchF2.py SELECTED all 300 500 ZEROS -0.5 1.5;  python3 evalF2.py ZEROS
    python3 finishF2.py logs/zF2b.txt 120 0.01724674854 OUT                (minerr)
    python3 finishF2.py logs/zF2c.txt 120 0.0573992 OUT swap               (medium)
    python3 finishF2.py logs/zF2c.txt 171 0.7772417 OUT swap               (smallcoef)
    python3 search13.py ../order13_nonlinear SEED SECONDS OUT;  python3 walk13.py ../order13_nonlinear SEED SECONDS OUT ZEROS_OF_E

Jobs: none running.
