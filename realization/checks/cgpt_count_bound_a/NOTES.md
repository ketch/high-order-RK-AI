# Notes for check A of `../cgpt_count_bound/CLAIM.md`

Results, with labels and the argument: `CHECK.md`. In short: claims 1-3 are correct [P] and checked for
p = 3..20000 [X]; the triangular-front refinement (claim 4) is correct [P], with three points of the written argument
to be completed (CHECK.md, "Where the written argument is incomplete"); built refined methods have the refined count
and order exactly p (trees p = 3..13 [M], over Q p = 3..12 [X], series up to p = 200 [M]).

## Files

- `code/counts.py`: layer-by-layer simulation of PROOF steps 3-5 (as written and refined), CLAIM.md's formula,
  `construction(p)` of `figures/stage_bounds.py` (extracted with ast), F identities and bounds, E(n) bounds.
- `code/build.py`: the construction, modified copy of `../nonlinear/build.py` (modes proof, tri, trigen, trinofree,
  plain; null-row and slope assertions). `code/verify.py`: unchanged copy of `../nonlinear/verify.py`.
- `code/run_trees.py`, `run_series.py`, `run_grid.py`, `run_rational.py`, `rational.sh`: the tests.
- `logs/`: outputs (home paths replaced by ~). `logs/run_series_trinofree_failed_count_assert.log` is a first run of
  the control that stopped at a wrong assertion in my script (it compared the control's count with the refined
  count); the corrected run is `logs/run_series_trinofree.log`.
- `methods/`: rational tableaux of the refined construction (headers give source and residual).

## Reproduce (from `code/`; times on one core)

    python3 counts.py 20000                       # about 4 min
    python3 counts.py 0 3 20000                   # construction(p) comparison, about 15 min (was split into 7 ranges)
    python3 run_trees.py 13 3                     # about 1 min
    python3 run_series.py tri $(seq 5 40) 50 60 70 80 100 120 150 200
    python3 run_series.py trigen $(seq 5 40) 50 60 80 100 150
    python3 run_series.py proof 5 8 11 14 20 30 60 100
    python3 run_series.py trinofree 11 13 20 30 60 100
    python3 run_grid.py 10
    bash rational.sh tri 12 OUTDIR; bash rational.sh trigen 11 OUTDIR   # p = 12 over Q: about 1.5 min

## Open

- Whether a written version of PROOF should replace the one-sentence paragraph by a refined statement of step 3
  (supervisor's decision; CHECK.md lists what it must contain).
- Not checked: the no-auxiliary endpoint ((5/2)p) of `cgpt/lower-bound-slack-constructions.md`.
