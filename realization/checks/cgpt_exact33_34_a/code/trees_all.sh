#!/bin/sh
# [N] All rooted trees through order p+1 (the project's realization/checks/tools/forest_random.py, rank-decision free; seed 7, 200 digits)
# on the five new exports (argument new) or on the five archived 110-digit tableaux (argument old). Run from the workstation folder.
R=$PWD/repo; T=$R/realization/checks/tools/forest_random.py
if [ "$1" = new ]; then
  for t in A33t_1 A33t_2 A33u_1; do echo "== $t"; python3 -B $T $R/search/solutions/s122_p33_exact$t.txt 122 34 7 200; done
  for t in B34a_1 B34a_59; do echo "== $t"; python3 -B $T $R/search/solutions/s131_p34_exact$t.txt 131 35 7 200; done
else
  for t in A33t_1 A33t_2 A33u_1; do echo "== $t"; python3 -B $T $R/realization/explicit33/methods/erk33_122_${t}d.txt 122 34 7 200; done
  for t in B34a_1 B34a_59; do echo "== $t"; python3 -B $T $R/realization/explicit34/methods/erk34_131_${t}d.txt 131 35 7 200; done
fi
