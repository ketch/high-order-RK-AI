#!/bin/zsh
# Runs the project's two testers on every tableau in realization/parallel/methods at the claimed order p
# (both report defects at orders 1..p+1). Usage: zsh run_testers.sh  (output to stdout)
T=../tools; M=../../parallel/methods
for f in $M/s*.txt; do
  s=$(sed -n 's/.* \([0-9]*\) stages.*/\1/p' $f | head -1); p=$(sed -n 's/.*classical order \([0-9]*\).*/\1/p' $f | head -1)
  echo "== ${f:t} s=$s p=$p"
  python3 $T/series_test_own.py $f $s $p
  python3 $T/forest_random.py $f $s $p 1 77
done
