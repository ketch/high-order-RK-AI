#!/bin/bash
# pipe39.sh TAG SEED ROUNDS LIVE LEFT : 39 stages, one core.  Each round: joint zeros (yj, 400 s), then the tree equations (yt, 900 s) from all joint zeros found so far by any job (tmp/yj*.txt), then tableaux and all-trees tests.
# Results: tmp/yj_TAG.txt, tmp/TAG_s.txt, built/TAG_i.txt; stops after the first round with a solution of the tree equations
T=$1; touch tmp/yj_$T.txt tmp/${T}_s.txt
for r in $(seq 1 $3); do
  s=$(($2+r)); echo "=== round $r"
  timeout -k 10 700 julia tmp/yj.jl $s 400 tmp/yj_$T.txt $4 $5
  cat tmp/yj*.txt | awk 'NF==39' | sort -u > tmp/${T}_in.txt
  [ -s tmp/${T}_in.txt ] && timeout -k 10 1300 julia tmp/yt.jl $s 900 tmp/${T}_s.txt tmp/${T}_in.txt
  if [ -s tmp/${T}_s.txt ]; then bash tmp/bt.sh tmp/${T}_s.txt $T build39.jl 39 20 4; exit; fi
done
