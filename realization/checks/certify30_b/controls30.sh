#!/bin/sh
# negative controls of own30.py on cert2.py's slice, box 1e-150: 1e-40 added after Newton to one equation, one mark ratio, or one
# coordinate of the center; each run must end with "rejected, as it should be"
R=../repo/realization; export PYTHONPATH=$HOME/rk_certify28/pylib
for c in eq:1 eq:90 eq:180 eq:236 eq:250 eq:271 mark:1 mark:3 mark:5 x0; do
  echo "=== control $c"
  python3 -B own30.py theirs $R/certify30/data/out30/box.json $R/moderate/explicit12/data/u30P_1.json opening30.json pred28_exact.json 2000 1e-150 ctl.json control=$c nojoin 2>&1 | grep -E "Krawczyk|control|Error|REJECTED" | tail -3
done
