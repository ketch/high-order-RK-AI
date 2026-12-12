# How many stages does a Runge–Kutta method of order p need?

This repository contains proofs, constructed methods, programs and working notes on the smallest number of stages of explicit and diagonally implicit (DIRK) Runge–Kutta methods of a given order. David I. Ketcheson had the idea to start this work after being contacted by Marlon Moenius, who shared surprising new results. D. K. Zhang had many strong results on this problem before this project started, and some of the current results in Zhang's repository [RKResearch](https://github.com/dzhang314/RKResearch) may supersede some of those given here.

**Status.** Nothing here is peer reviewed. Most of the programs, proofs and notes were written by AI agents (mainly Claude, with some notes by ChatGPT), directed by David I. Ketcheson. Most results were checked by separate agents, and not all of them have been read by a person. The notes are a dated record of the work, so older files can be superseded by later ones. Start with the two summaries:

- [`stage_bounds.md`](stage_bounds.md): known bounds at each order, with sources.
- [`FINDINGS.md`](FINDINGS.md): numbered list of results, with how each was checked and where its files are.

## Main results

Lower bounds from this project, and the methods with the fewest stages known to us. Unless marked otherwise, the methods were constructed in this project.

![Lower and upper bounds on the number of stages of explicit Runge–Kutta methods of orders 1 to 32; the top axis gives the number of order conditions (rooted trees with at most p vertices)](figures/stage_bounds.svg)

Explicit methods. The minimum is known up to order 13. Exact methods have exact coefficients or a proof of existence.

| explicit, order | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stages needed, at least | 13 | 15 | 17 | 19 | 22 | 24 | 27 | 30 | 33 | 36 | 39 | 42 | 46 | 48 | 51 | 54 | 58 | 60 | 63 | 66 | 70 | 72 | 75 | 78 |
| method with | 13ᵃ | 15ᵇ | 17ᶻ | 19 | 22 | 25 | 28 | 31 | 35 | 39 | 43 | 47 | 52 | 56 | 60 | 65 | 71 | 76 | 83 | 88\* | 94\* | 100\* | 107\* | 115\* |

| DIRK, order | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| stages needed, at least | 15 | 18 | 20 | 23 | 25 | 28 | 30 | 33 | 35 | 38 | 40 |
| method with | 15ᶻ | 18ᶻ | 20 | 23 | 26 | 29 | 32\* | 36\* | 39\* | 43\* | 47\* |

At order 33 the best explicit method has 122 stages and at order 34 131 stages: methods of this project found numerically (FINDINGS 203, 219), whose existence with real algebraic coefficients was proved by ChatGPT with interval arithmetic (FINDINGS 219, `cgpt/exact33-34/`). Exact methods of orders 35, 36 and 37 have 158, 174 and 191 stages (FINDINGS 218; constructed by ChatGPT, `cgpt/order35/` to `cgpt/order37/`). The lower bounds at orders 33 to 37 are 82, 85, 89, 92 and 96.

\* Numerical: the order conditions hold to many digits, but the existence of an exact method is not proved. For the other methods of this project, existence is proved by hand together with interval arithmetic.

ᶻ Methods by D. K. Zhang ([RKResearch](https://github.com/dzhang314/RKResearch)).  ᵃ S. Khashin (2009, numerical) and M. Moenius (2026, exact coefficients).  ᵇ M. Stepanov (2025).

Where the best explicit method is numerical, exact methods (real algebraic coefficients) need a few more stages:

| exact, order | 28 | 29 | 30 | 31 |
|---|---|---|---|---|
| method with | 89 | 94 | 100 | 116 |

The existence proofs at orders 16 to 27 and the method of order 31 were constructed by ChatGPT for this project; the method of order 31 is in `cgpt/order31/`, and ChatGPT's earlier exact methods of orders 29 and 30 (100 and 106 stages) are in `cgpt/exact-stage-gaps/`. The existence of the 89-stage method of order 28 was proved in `realization/certify28/` with ChatGPT's certificate of its first part (FINDINGS 174), and those of the 94-stage method of order 29 and the 100-stage method of order 30 in `realization/certify29/` and `realization/certify30/` with the same first part (FINDINGS 191, 190).

The next figure shows the first differences of the curves above: the increase in the number of stages from order p−1 to order p.

![Increase in the number of stages from order p−1 to order p, for the lower bound and the best known explicit methods of orders 2 to 32; the top axis gives the number of new order conditions (rooted trees with exactly p vertices)](figures/stage_differences.svg)

So the minimum is 19 stages at order 12 and 22 at order 13 for explicit methods, and 20 at order 14 and 23 at order 15 for DIRK methods with real coefficients. The lower bounds use only the order conditions for linear problems y′ = M(t)y, and hold over every field of characteristic 0.

For large p the smallest number of stages of explicit methods grows like p^(3/2). This theorem is due to M. Moenius ([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)); a separate proof of the lower bound and a construction with about (2/3)p^(3/2) stages, which uses ideas of Moenius, are in this repository.

![Lower and upper bounds on the number of stages of explicit Runge–Kutta methods up to order 100; the top axis gives the number of order conditions (rooted trees with at most p vertices)](figures/stage_bounds_large.svg)

Explicit methods up to order 100. Dashed: the bounds given by formulas. Solid: the best bounds known to us at each order. From order 32 on, the solid upper bound is the number of stages of the construction.

## Where things are

| folder | content |
|---|---|
| `writeup/` | manuscripts; `writeup/proof/short_proofs.tex` has the lower bounds and the construction for large p |
| `realization/` | most of the results above: proofs, methods, and independent checks in `realization/checks/` |
| `lean/` | Lean 4 proof that order p ≥ 9 needs at least p+4 stages, and that 13 is the minimum at order 9 |
| `search/` | numerical searches; methods found in `search/solutions/` |
| `analysis/` | earlier analysis and certificates, including an exact 18-stage method of order 11 |
| `figures/` | the plots above and the scripts that draw them; [`figures/structure/`](figures/structure/README.md) explains the structure of the methods in five figures (as of 2026-12-08) |
| `data/` | published methods by other authors, with sources |
| `cgpt/` | notes and scripts written by ChatGPT, kept for the record; not all of them were checked |

Coefficients of the new methods:

- Explicit, order 12: `realization/one_more/order12_opt/methods/` (the most practical ones) and `realization/one_more/order12_nonlinear/methods/`
- Explicit, orders 13 and 14: `realization/one_more/order13_nonlinear/methods/`, `realization/one_more/order14_nonlinear2/methods/`; numerical methods of order 14 with smaller errors or coefficients: `realization/one_more/order13_14_opt/methods/`
- Explicit, order 15: `realization/checks/order15_28/cert_s28_p15.txt`
- Explicit, order 16: `realization/one_more/order16_31/methods/` (existence proof: `realization/checks/orders16_21_exact/`)
- Explicit, order 17: `realization/one_more/order17c/methods/` (existence proof: `realization/checks/order17_exact/`); order 18: `realization/moderate/explicit18two/methods/`; order 19: `realization/moderate/explicit19two/methods/` (existence proofs for both: `realization/checks/orders18_19_exact/`); order 20: `cgpt/certify-17-20-23/s47-p20.txt` (existence proof: `realization/checks/orders20_23_exact/`); order 21: `cgpt/priority-work/s52-p21.txt` (existence proof: `realization/checks/orders16_21_exact/`); order 22: `cgpt/priority-work/s56-p22.txt` (existence proof: `realization/checks/order22_exact/`)
- Explicit, order 23: `cgpt/certify-17-20-23/s60-p23.txt` (existence proof: `realization/checks/orders20_23_exact/`); orders 24 and 25: `cgpt/certify-24/s65-p24.txt` and `s71-p25.txt` (existence proofs: `realization/checks/orders24_25_exact/`); orders 26 and 27: `cgpt/certify-26-27/s76-p26.txt` and `s83-p27.txt` (existence proofs: `realization/checks/orders26_27_exact/`); orders 28 and 31: `realization/moderate/explicit13/methods/`; orders 29 and 30: `realization/moderate/explicit12/methods/`
- DIRK, orders 14 and 15: `realization/dirk/order14_nonlinear/methods/`, `realization/dirk/order15/methods/`
- DIRK, order 16: `realization/dirk/order16b/methods/`
- DIRK, orders 17 and 18: `realization/dirk/order17/methods/`, `realization/dirk/order18b/methods/`
- DIRK, order 19: `realization/dirk/order20/methods/`; order 20: `realization/dirk/order20c/methods/`; order 21: `realization/dirk/order21b/methods/`; order 22: `realization/dirk/order22b/methods/`

Files such as `CLAUDE.md`, `MANAGER_STATE.md` and `SUPERVISOR_STATE.md` are instructions and status notes of the AI agents, kept as a record. Paths and machine names in the files were replaced by placeholders, so some scripts need their paths adjusted.

## License

The work of this project is under the BSD 2-clause license (`LICENSE`), except for the manuscripts in `writeup/`, for which no license is given yet. Material by others keeps its own license: see [`THIRD_PARTY.md`](THIRD_PARTY.md).
