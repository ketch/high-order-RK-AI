#!/bin/sh
# negative controls of own2.py (each must end with "Krawczyk test failed"), theirs slice, box 1e-200
R=$HOME/rk_check28b/repo/realization
for c in eq:1 eq:40 eq:77 eq:128 eq:140 eq:155 mark:1 mark:3 mark:5 x0; do
  echo "=== control $c"
  python3 -B own2.py theirs fixed28.json $R/moderate/explicit8/data/t28b_1.json opening28.json pred28_fixed.json 2000 1e-200 ctl.json control=$c 2>&1 | grep -E "Krawczyk|Error|control" | tail -3
  echo "exit status $?"
done
