# Material from other sources

The BSD 2-clause license in `LICENSE` covers the work of this project. It does not cover the material listed here, which keeps its own license.

## D. K. Zhang, RKResearch (Apache License 2.0)

Source: <https://github.com/dzhang314/RKResearch>. License text: `LICENSES/Apache-2.0.txt`. The source repository has no NOTICE file (checked 2026-12-08).

Unmodified copy:

- `realization/moderate/dirk/data/zhang_dirk10_11.json` and `realization/moderate/dirk2/data/zhang_dirk10_11.json`: `ai-generated/research/causal-profile-reduction/dirk-order10-eleven-real-coefficients.json` (only the file name was changed).

Converted or modified:

- `search/solutions/s17_p11_zhang_rkresearch.txt`: the 17-stage method of order 11 from `ai-generated/research/erk11-seventeen-double-real/tableau.json`, commit d325941d905e530e22816382d7b6d726466a42ed, written in another format.
- `realization/checks/dirk_lower/zhang12_modP.json`: the 15-stage DIRK method of order 12 (`ai-generated/research/dirk12-fifteen-midpoint-real-upper`), reduced modulo a prime.
- `zseeds.py`, `endblock.py` and `assemble.py` in `realization/moderate/dirk/` and `realization/moderate/dirk2/`, `realization/moderate/dirk/extend.py`, and `realization/moderate/dirk2/endblock20.py`: numbers, formulas and constructions from Zhang's files, programmed again here. Each file names its source.
- `realization/moderate/explicit2/build20.py`, `build49.py`, `build49w.py`, `first9w.py` and `prefix.py`, and the methods `erk20_*.txt` in `realization/moderate/explicit2/methods/` (removed 2026-12-12; see realization/cleanup/METHODS.md): the first 20 or 26 stages follow Zhang's 51-stage method of order 20, rebuilt here.
- `cgpt/order21/`, `cgpt/order21_56/`, `cgpt/order22/`, `cgpt/order22_60/`, `cgpt/order23/`, `cgpt/order24/`: the methods of orders 21 to 24 use the same dense block of 26 stages (through `build20.py`).
- `erk21_54_a.txt` and `erk22_58_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) in `realization/moderate/explicit3/methods/`: new methods whose first 26 stages follow the same block. `build.py`, `build9.py`, `build10.py`, `build20.py` and `build_gen.py` in `realization/moderate/explicit3/` use or continue the programs of `explicit2/`.
- `search/solutions/s52_p21_realization_a.txt` and `search/solutions/s52_p21_realization_b.txt` (from `realization/moderate/explicit20to22/`): new methods whose first 26 stages follow the same block.
- `cgpt/exact-stage-gaps/s49-p20.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md): a new method with exact coefficients whose first 26 stages follow the same block (through `build20.py`).
- `order19_37b.txt` and `order20_41.txt` in `realization/moderate/dirk2/methods/`: new DIRK methods whose last stages are built with Zhang's end blocks.

Other files use or quote Zhang's results and ideas, and say so where they do.

## D. K. Zhang, RungeKuttaToolKit.jl (MIT License)

Source: <https://github.com/dzhang314/RungeKuttaToolKit.jl>. License text: `LICENSES/MIT-RungeKuttaToolKit.txt`. `search/rkfast.py` is a new program that follows its instruction table for order conditions; `search/rkjit.py` and the faster evaluators derived from them use the same table.

## M. Moenius (CC BY 4.0)

Source: *An explicit 13-stage Runge-Kutta method of order 9 with exact algebraic coefficients*, <https://doi.org/10.5281/zenodo.23874041>. License: <https://creativecommons.org/licenses/by/4.0/>.

- `data/moenius13_order9_tower.json`, `data/moenius13_order9_16_embeddings.json` and `data/khashin13_order9_refined_S1.txt`: unmodified copies of three files in the folder `results` of the ancillary archive, renamed. The last one is Khashin's method of 2009, refined to 250 digits by Moenius.
- `lean/RKBound/Witness/`: certificates computed from these coefficients.

`realization/checks/moenius/` checks a second paper by Moenius, *Explicit Runge-Kutta methods of order p need Theta(p^{3/2}) stages*, <https://doi.org/10.5281/zenodo.24887326> (CC BY 4.0), with programs written here.

## M. Stepanov (CC0)

`data/stepanov15_order10.txt` and `realization/moderate/explicit2/data/stepanov15_order10.txt`: coefficients of the 15-stage method of order 10, <https://doi.org/10.5281/zenodo.15429897>.
