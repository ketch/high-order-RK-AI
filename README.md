# How many stages does a Runge–Kutta method of order p need?

This repository contains proofs, constructed methods, programs and working notes on the smallest number of stages of explicit and diagonally implicit (DIRK) Runge–Kutta methods of a given order. David I. Ketcheson had the idea to start this work after being contacted by Marlon Moenius, who shared surprising new results. D. K. Zhang had many strong results on this problem before this project started, and some of the current results in Zhang's repository [RKResearch](https://github.com/dzhang314/RKResearch) may supersede some of those given here.

**Status.** Nothing here is peer reviewed. Most of the programs, proofs and notes were written by AI agents (mainly Claude, with some notes by ChatGPT), directed by David I. Ketcheson. Most results were checked by separate agents, and not all of them have been read by a person. The notes are a dated record of the work, so older files can be superseded by later ones. Start with the two summaries:

- [`stage_bounds.md`](stage_bounds.md): known bounds at each order, with sources.
- [`FINDINGS.md`](FINDINGS.md): numbered list of results, with how each was checked and where its files are.

## Main results

Lower bounds from this project, and the methods with the fewest stages known to us. Unless marked otherwise, the methods were constructed in this project.

![Lower and upper bounds on the number of stages of explicit Runge–Kutta methods of orders 1 to 41; the top axis gives the number of order conditions (rooted trees with at most p vertices)](figures/stage_bounds.svg)

Explicit methods. The minimum is known up to order 14. Exact methods have exact coefficients or a proof of existence.

| explicit, order | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 41 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stages needed, at least | 13 | 15 | 17 | 19 | 22 | 25ᵈ | 27 | 30 | 33 | 36 | 39 | 42 | 46 | 48 | 51 | 54 | 58 | 60 | 63 | 66 | 70 | 72 | 75 | 78 | 82 | 85 | 89 | 92 | 96 | 99 | 103 | 106 | 110 |
| method with | 13ᵃ | 15ᵇ | 17ᶻ | 19 | 22 | 25 | 28 | 31 | 35 | 39 | 43 | 47 | 52 | 56 | 60 | 65 | 71 | 76 | 83 | 88 | 94 | 100 | 107 | 115 | 122ᶜ | 131ᶜ | 140ᶜ | 147ᶜ | 157ᶜ | 166ᶜ | 172ᶜ | 180ᶜ | 187ᶜ |

| DIRK, order | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| stages needed, at least | 15 | 18 | 20 | 23 | 25 | 28 | 30 | 33 | 35 | 38 | 40 |
| method with | 15ᶻ | 18ᶻ | 20 | 23 | 26 | 29 | 32\* | 36\* | 39\* | 43\* | 47\* |

ᶜ At orders 33 and 34: methods of this project found numerically (FINDINGS 203, 219), whose existence with real algebraic coefficients was proved by ChatGPT (FINDINGS 219, `cgpt/exact33-34/`); at orders 35 to 38: exact methods constructed by ChatGPT (FINDINGS 221, `cgpt/reduced33-38/`; at order 36 one stage fewer, FINDINGS 227, `cgpt/order36-gap/`); at orders 39 and 40: exact methods constructed by ChatGPT (FINDINGS 225, `cgpt/order39-40/`); at order 41: an exact method constructed by ChatGPT (FINDINGS 228, `cgpt/order41/`). At orders 28 to 32 the methods were found numerically by this project and their existence proved by interval arithmetic (FINDINGS 190, 191, 224).

\* Numerical: the order conditions hold to many digits, but the existence of an exact method is not proved. For the other methods of this project, existence is proved by hand together with interval arithmetic.

ᵈ No method with 24 stages has order 14, even for linear problems: a computer-assisted proof built on ChatGPT's case split (`cgpt/order14-24/`), checked twice (FINDINGS 265, 266; write-up in `writeup/order14/`, a draft).

ᶻ Methods by D. K. Zhang ([RKResearch](https://github.com/dzhang314/RKResearch)).  ᵃ S. Khashin (2009, numerical) and M. Moenius (2026, exact coefficients).  ᵇ M. Stepanov (2025).

The existence proofs at orders 16 to 27 and the method of order 31 were constructed by ChatGPT for this project; the method of order 31 is in `cgpt/order31/`, and ChatGPT's earlier exact methods of orders 29 and 30 (100 and 106 stages) are in `cgpt/exact-stage-gaps/`. The existence of the 89-stage method of order 28 was proved in `realization/certify28/` with ChatGPT's certificate of its first part (FINDINGS 174), and those of the 94-stage method of order 29 and the 100-stage method of order 30 in `realization/certify29/` and `realization/certify30/` with the same first part (FINDINGS 191, 190).

The next figure shows the first differences of the curves above: the increase in the number of stages from order p−1 to order p.

![Increase in the number of stages from order p−1 to order p, for the lower bound and the best known explicit methods of orders 2 to 41; the top axis gives the number of new order conditions (rooted trees with exactly p vertices)](figures/stage_differences.svg)

So the minimum is 19 stages at order 12, 22 at order 13 and 25 at order 14 for explicit methods, and 20 at order 14 and 23 at order 15 for DIRK methods with real coefficients. The lower bounds use only the order conditions for linear problems y′ = M(t)y, and hold over every field of characteristic 0.

For large p the smallest number of stages of explicit methods grows like p^(3/2). This theorem is due to M. Moenius ([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)); a separate proof of the lower bound and a construction with about (2/3)p^(3/2) stages, which uses ideas of Moenius, are in this repository.

![Lower and upper bounds on the number of stages of explicit Runge–Kutta methods up to order 100; the top axis gives the number of order conditions (rooted trees with at most p vertices)](figures/stage_bounds_large.svg)

Explicit methods up to order 100. Dashed: the bounds given by formulas. Solid: the best bounds known to us at each order. At orders 44 to 50 the solid upper bound is 266, at orders 52 to 60 it is 348 and at orders 92 to 100 it is 769, from methods of orders 50, 60 and 100 with rational coefficients constructed by ChatGPT (FINDINGS 263, 264, 267, `cgpt/order50/`, `cgpt/order60/`, `cgpt/order100/`). At the other orders from 42 on it is the number of stages of the general construction (FINDINGS 55, 268; `realization/nonlinear/PROOF.md`, proved in Lean 4, FINDINGS 273), which proves that rational methods with that many stages exist; none of them is stored. The order-100 method cannot usefully be written in decimals (its entries reach 3·10¹⁰⁵⁷); it is stored as an exact recipe and in factored form with 4000 digits (`search/solutions/s769_p100_README.md`).

## Where things are

| folder | content |
|---|---|
| `writeup/` | manuscripts; `writeup/proof/short_proofs.tex` has the lower bounds and the construction for large p |
| `realization/` | most of the results above: proofs, methods, and independent checks in `realization/checks/` |
| `lean/` | Lean 4 proofs: the lower bounds of `writeup/proof/short_proofs.tex` (library `RKShort`: orders 5 to 10, ⌈3p/2⌉ for p ≥ 11, 5q−11 and 5q−8 from order 11 on; FINDINGS 269); the bound (2/3)(q−3)^{3/2} − q/2, q = ⌊p/2⌋, so that the number of stages grows faster than linearly (FINDINGS 278); that the minima at orders 5 to 11 are exactly 6, 7, 9, 11, 13, 15 and 17 stages, with methods that attain them (FINDINGS 270, 271, 277; order 11 through D. K. Zhang's Lean proof); the general construction, rational methods of order p with at most ⌊(2/3)p^{3/2} + 3p⌋ stages for every p ≥ 3 (library `RKGen`, FINDINGS 273); and the earlier proof that order p ≥ 9 needs at least p+4 stages and that 13 is the minimum at order 9 |
| `search/` | numerical searches; methods found in `search/solutions/` |
| `analysis/` | earlier analysis and certificates |
| `figures/` | the plots above and the scripts that draw them; [`figures/structure/`](figures/structure/README.md) explains the structure of the methods in five figures (as of 2026-12-16) |
| `data/` | published methods by other authors, with sources |
| `cgpt/` | notes and scripts written by ChatGPT, kept for the record; not all of them were checked |

Coefficients of the new methods:

- Explicit, order 12: `search/solutions/s19_p12_realization_{balanced,minerr,smallcoef}.txt` (the most practical ones), `s19_p12_realization_opt_try1.txt` and `s19_p12_realization_{first,small}.txt`
- Explicit, orders 13 and 14: `search/solutions/s22_p13_realization_first.txt`, `search/solutions/s25_p14_realization_{first,small,smaller}.txt`; numerical methods of order 14 with smaller errors or coefficients: `search/solutions/s25_p14_realization_{medium,minerr,smallcoef}.txt`
- Explicit, order 15: `search/solutions/s28_p15_realization_first.txt`
- Explicit, order 16: `search/solutions/s31_p16_realization_first.txt` (existence proof: `realization/checks/orders16_21_exact/`)
- Explicit, order 17: `search/solutions/s35_p17_realization_{first,a,b,c}.txt` (existence proof: `realization/checks/order17_exact/`); order 18: `search/solutions/s39_p18_realization_first.txt`; order 19: `search/solutions/s43_p19_realization_first.txt` (existence proofs for both: `realization/checks/orders18_19_exact/`); order 20: `search/solutions/s47_p20_cgpt.txt` (existence proof: `realization/checks/orders20_23_exact/`); order 21: `search/solutions/s52_p21_cgpt.txt` (existence proof: `realization/checks/orders16_21_exact/`); order 22: `search/solutions/s56_p22_cgpt.txt` (existence proof: `realization/checks/order22_exact/`)
- Explicit, order 23: `search/solutions/s60_p23_cgpt.txt` (existence proof: `realization/checks/orders20_23_exact/`); orders 24 and 25: `search/solutions/s65_p24_cgpt.txt` and `search/solutions/s71_p25_cgpt.txt` (existence proofs: `realization/checks/orders24_25_exact/`); orders 26 and 27: `search/solutions/s76_p26_cgpt.txt` and `search/solutions/s83_p27_cgpt.txt` (existence proofs: `realization/checks/orders26_27_exact/`); orders 28 and 31: `search/solutions/s88_p28_exactb28w_1.txt` and `search/solutions/s107_p31_exactj31P_94.txt`; orders 29 and 30: `search/solutions/s94_p29_certify29_c29.txt`, `s94_p29_certify29_c29s.txt` and `search/solutions/s100_p30_certify30.txt`
- DIRK, orders 14 and 15: `realization/dirk/order14_nonlinear/methods/`, `realization/dirk/order15/methods/`
- DIRK, order 16: `realization/dirk/order16b/methods/`
- DIRK, orders 17 and 18: `realization/dirk/order17/methods/`, `realization/dirk/order18b/methods/`
- DIRK, order 19: `realization/dirk/order20/methods/`; order 20: `realization/dirk/order20c/methods/`; order 21: `realization/dirk/order21b/methods/`; order 22: `realization/dirk/order22b/methods/`

Files such as `CLAUDE.md` and `realization/SUPERVISOR_STATE.md` are instructions and current status notes of the AI agents. Paths and machine names in the files were replaced by placeholders, so some scripts need their paths adjusted.

## How to cite

To cite this repository, use the metadata in [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this repository" button turns it into BibTeX or APA):

```bibtex
@software{ketcheson2026stages,
  author  = {Ketcheson, David I.},
  title   = {How many stages does a {Runge--Kutta} method of order $p$ need?
             {Lower} bounds, methods and proofs},
  year    = {2026},
  url     = {https://github.com/ketch/high-order-RK-AI},
  note    = {Commit <hash>, accessed <date>}
}
```

The repository changes as the work goes on, so give the commit you used. To cite a particular result, give its number in [`FINDINGS.md`](FINDINGS.md) (for example "FINDINGS 268") together with the commit.

Results by other authors that are reproduced or checked here should be cited from their original sources:

- M. Moenius, *Explicit Runge-Kutta methods of order p need Theta(p^{3/2}) stages*, <https://doi.org/10.5281/zenodo.24887326>, for the growth of the number of stages like p^(3/2);
- M. Moenius, *An explicit 13-stage Runge-Kutta method of order 9 with exact algebraic coefficients*, <https://doi.org/10.5281/zenodo.23874041>;
- D. K. Zhang, [RKResearch](https://github.com/dzhang314/RKResearch), for the methods marked ᶻ above, and [RungeKuttaToolKit.jl](https://github.com/dzhang314/RungeKuttaToolKit.jl), whose evaluation of the order conditions the programs here follow;
- S. I. Khashin, A symbolic-numeric approach to the solution of the Butcher equations, *Canad. Appl. Math. Quart.* 17(3) (2009), for the 13-stage method of order 9;
- M. Stepanov, the 15-stage method of order 10, <https://doi.org/10.5281/zenodo.15429897>.

[`stage_bounds.md`](stage_bounds.md) gives the source of each bound, and [`THIRD_PARTY.md`](THIRD_PARTY.md) lists the files taken from other authors.

## License

The work of this project is under the BSD 2-clause license (`LICENSE`), except for the manuscripts in `writeup/`, for which no license is given yet. Material by others keeps its own license: see [`THIRD_PARTY.md`](THIRD_PARTY.md).
