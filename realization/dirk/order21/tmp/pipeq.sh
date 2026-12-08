#!/bin/bash
# pipeq.sh TAG SEED ROUNDS : real right ends for the joint visible zeros tmp/jv_*.txt (zq, 500 s), the tree equation (zt, 100 s), tableaux and all-trees tests, on one core
T=$1; touch tmp/jo_$T.txt tmp/so_$T.txt
for r in $(seq 1 $3); do
  s=$(($2+r)); echo "=== round $r"; cat tmp/jv_*.txt | awk 'NF==29' > in/jv_$T.txt; [ -s in/jv_$T.txt ] || { echo "no joint visible zeros"; exit; }
  timeout -k 10 900 julia tmp/zq.jl $s 500 tmp/jo_$T.txt in/jv_$T.txt pools/pool1.txt pools/pool2.txt pools/pool3.txt
  [ -s tmp/jo_$T.txt ] || continue
  timeout -k 10 400 julia tmp/zt.jl $s 100 tmp/so_$T.txt tmp/jo_$T.txt
  if [ -s tmp/so_$T.txt ]; then shuf -n 4 tmp/so_$T.txt > tmp/sel_${T}_$r.txt; bash tmp/bt.sh tmp/sel_${T}_$r.txt ${T}_$r build43.jl 43 21 4; fi
done
