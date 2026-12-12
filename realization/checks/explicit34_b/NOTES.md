# Check B of the order-34 methods (131 stages): notes

Date: 2026-12-12. Checker B, reporting to the realization supervisor. The report is `CHECK.md` (verdict, numbered
corrections, all results with labels). This file only lists how to reproduce and what is open.

## Results (details and labels in CHECK.md)

- Rebuild with the author's pipeline from repository data: bit-identical zeros and tableaux [X].
- Bookkeeping 131 = 69 + 17 + 45, order 17 + 14 + 3 = 34, recipe constraints satisfied [X].
- Precision: the 80-digit seed is the limit [N]; with the seed rebuilt to 110 digits the defects through order 34 drop to
  9.5e-76 and 1.6e-72 (stored: 1.3e-48, 5.3e-45); improved tableaux in `methods/`.
- The 20 equations are independent at both zeros and Newton converges quadratically [N]; `hpr.jl` itself converges
  linearly (chord iteration).
- Own tree test: order 34, not 35, for all four tableaux [N].
- NOTES wording: seven corrections (CHECK.md).

## Reproduction (workstation folder `rk_chk34b`)

    # w/ = copy of the author's *.jl *.py *.sh tools/ ; data from the repository (CHECK.md Sec. 1)
    bash w/rebuild.sh 1 data/s47_p20_first.txt B34a_1          # and 59
    # s20/ = copy of the explicit20b workstation folder
    DPS=112 DIG=110 python3 -B build_n_dig.py data/s20_47_e2_1.json data/s20_47_e2_1.first.json:data/s20_47_e2_B.seed out/s47_d110.txt
    bash w/reseed.sh d110                                        # build12d.py with the 110-digit seed, forest tests
    RED=redup julia --project=JLENV newton_check.jl data/B34a.zeros.jsonl 1 data/k17T1.json 1200 7
    julia treetest.jl TABLEAU 131 36 SEED 60 28
    python3 bookkeeping.py TABLEAU SEEDFILE ZERO.json data/k17T1.json      # laptop, about 10 s

## Open

- The improved tableaux (`methods/*_seed110.txt`) are checked here only with the author's forest/series tools and my tree
  test; checker A has not seen them.
- Not done: new random series systems, ODE integrations, the k17S / B34s first part, the chain-rank statements.
