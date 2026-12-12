#!/bin/sh
# [N] All rooted trees through order p+1 (the project's realization/checks/tools/forest_random.py; seed 7, 200 digits)
# on the four new exports (argument new) or on the four archived tableaux (argument old). Run in WORK.
R=$PWD/repo; T=$R/realization/checks/tools/forest_random.py; E=$R/cgpt/certify-records-28-32/tableaux
if [ "$1" = new ]; then
  echo "== b28w_1"; python3 -B $T $E/s88_p28_exactb28w_1.txt 88 29 7 200
  echo "== j31P_94"; python3 -B $T $E/s107_p31_exactj31P_94.txt 107 32 7 200
  for l in 120 231; do echo "== Z32s_$l"; python3 -B $T $E/s115_p32_exactZ32s_$l.txt 115 33 7 200; done
else
  echo "== b28w_1"; python3 -B $T $R/realization/moderate/explicit13/methods/erk28_88_a.txt 88 29 7 200
  echo "== j31P_94"; python3 -B $T $R/realization/moderate/explicit13/methods/erk31_107_a.txt 107 32 7 200
  for l in 120 231; do echo "== Z32s_$l"; python3 -B $T $R/realization/diag32/methods/erk32_115_Z32s_${l}d.txt 115 33 7 200; done
fi
