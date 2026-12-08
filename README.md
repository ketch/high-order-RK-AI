# How many stages does a Runge–Kutta method of order p need?

This repository contains proofs, constructed methods, programs and working notes on the smallest number of stages of explicit and diagonally implicit (DIRK) Runge–Kutta methods of a given order.

**Status.** Nothing here is peer reviewed. Most of the programs, proofs and notes were written by AI agents (mainly Claude, with some notes by ChatGPT), directed by David I. Ketcheson. Most results were checked by separate agents, and not all of them have been read by a person. The notes are a dated record of the work, so older files can be superseded by later ones. Start with the two summaries:

- [`stage_bounds.md`](stage_bounds.md): known bounds at each order, with sources.
- [`FINDINGS.md`](FINDINGS.md): numbered list of results, with how each was checked and where its files are.

## Main results

Best known stage counts. Bold: from this project. "Zhang" is the number stated in D. K. Zhang's repository [RKResearch](https://github.com/dzhang314/RKResearch), read in December 2026.

| explicit, order | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| at least | 13 | 15 | 17 | 19 | 22 | 24 | 27 | 29 | 32 | 34 | 37 | 39 |
| Zhang | | | 17 | 20 | 23 | 26 | 31 | 34 | 38 | 42 | 46 | 51 |
| best known | 13 | 15 | 17 | **19** | **22** | **25** | **29**\* | 34 | **37**\* | **41**\* | **45**\* | **49**\* |

| DIRK, order | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| at least | 15 | 18 | 20 | 23 | 25 | 28 | 30 | 33 | 35 |
| Zhang | 15 | 18 | 21 | 24 | 27 | 30 | 34 | 38 | 42 |
| best known | 15 | 18 | **20** | **23** | 27 | 30 | 34 | **37**\* | **41**\* |

\* Numerical: the order conditions hold to many digits, but the existence of an exact method is not proved. For the other bold entries, existence is proved by hand together with interval arithmetic. At order 15 this is also done for a method with 30 stages.

The methods of order 9 to 11 are due to Khashin and Moenius (9), Stepanov (10) and Zhang (11). The lower bounds in the first table are proved here from the order conditions for linear problems y′ = M(t)y alone, over every field of characteristic 0. For all order conditions, Zhang had stated the bounds at orders 9 to 12 before, over the reals; see `stage_bounds.md` for details.

For large p the smallest number of stages of explicit methods grows like p^(3/2). This theorem is due to M. Moenius ([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)); a separate proof of the lower bound and a construction with about (2/3)p^(3/2) stages are in this repository.

## Where things are

| folder | content |
|---|---|
| `writeup/` | manuscripts; `writeup/proof/short_proofs.tex` has the lower bounds and the construction for large p |
| `realization/` | most of the results above: proofs, methods, and independent checks in `realization/checks/` |
| `lean/` | Lean 4 proof that order p ≥ 9 needs at least p+4 stages, and that 13 is the minimum at order 9 |
| `search/` | numerical searches; methods found in `search/solutions/` |
| `analysis/` | earlier analysis and certificates, including an exact 18-stage method of order 11 |
| `data/` | published methods by other authors, with sources |
| `cgpt/` | notes and scripts written by ChatGPT, kept for the record; not all of them were checked |

Coefficients of the new methods:

- Explicit, order 12: `realization/one_more/order12_opt/methods/` (the most practical ones) and `realization/one_more/order12_nonlinear/methods/`
- Explicit, orders 13 and 14: `realization/one_more/order13_nonlinear/methods/`, `realization/one_more/order14_nonlinear2/methods/`
- Explicit, order 15: `realization/one_more/order15/methods/` (29 stages, numerical) and `realization/moderate/cert15/erk15_30_cert.txt` (30 stages)
- Explicit, orders 17 to 20: `realization/moderate/explicit2/methods/`
- DIRK, orders 14 and 15: `realization/dirk/order14_nonlinear/methods/`, `realization/dirk/order15/methods/`
- DIRK, orders 19 and 20: `realization/moderate/dirk2/methods/`

Files such as `CLAUDE.md`, `MANAGER_STATE.md` and `SUPERVISOR_STATE.md` are instructions and status notes of the AI agents, kept as a record. Paths and machine names in the files were replaced by placeholders, so some scripts need their paths adjusted.

## License

The work of this project is under the BSD 2-clause license (`LICENSE`), except for the manuscripts in `writeup/`, for which no license is given yet. Material by others keeps its own license: see [`THIRD_PARTY.md`](THIRD_PARTY.md).
