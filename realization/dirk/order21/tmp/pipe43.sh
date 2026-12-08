#!/bin/bash
# pipe43.sh TAG SEED ROUNDS : 43 stages, one core.  Each round: joint zeros (zl, 600 s, from all live zeros tmp/zr*.txt and left ends tmp/sa*.txt, tmp/sw*.txt, tmp/sx*.txt), the tree equation (zt, 100 s), then tableaux and all-trees tests
T=$1; touch tmp/jo_$T.txt tmp/so_$T.txt
for r in $(seq 1 $3); do
  s=$(($2+r)); echo "=== round $r"; cat tmp/zr*.txt > in/live_$T.txt; cat tmp/sa*.txt tmp/sw*.txt tmp/sx*.txt | awk 'NF==26' | shuf -n 4000 > in/sall_$T.txt
  [ -s in/live_$T.txt ] || { echo "no live zeros"; exit; }
  timeout -k 10 1000 julia tmp/zl.jl $s 600 tmp/jo_$T.txt in/live_$T.txt in/sall_$T.txt
  [ -s tmp/jo_$T.txt ] || continue
  timeout -k 10 400 julia tmp/zt.jl $s 100 tmp/so_$T.txt tmp/jo_$T.txt
  if [ -s tmp/so_$T.txt ]; then shuf -n 4 tmp/so_$T.txt > tmp/sel_${T}_$r.txt; bash tmp/bt.sh tmp/sel_${T}_$r.txt ${T}_$r build43.jl 43 21 4; else julia build43.jl tmp/jo_$T.txt 1 built/lin_${T}_$r.txt 520 lin && python3 tmp/forest_random.py built/lin_${T}_$r.txt 43 21; fi
done
