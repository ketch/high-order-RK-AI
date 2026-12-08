#!/bin/bash
# pipe47.sh TAG SEED ROUNDS V31 : on one core: joint zeros (pd.jl, 400 s), tree equations (pt.jl, 900 s), tableaux and both all-trees tests of at most 2 solutions per round
P="pools/pool1.txt pools/pool2.txt pools/pool3.txt"
for r in $(seq 1 $3); do s=$(($2*100+r)); j=tmp/$1_j.txt; t=tmp/$1_t$r.txt; touch $j $t
  echo "=== round $r joint zeros"; timeout 600 julia tmp/pd.jl $s 400 $j $4 $P; [ -s $j ] || continue
  echo "=== round $r tree equations"; timeout 1300 julia tmp/pt.jl $s 900 $t $j; [ -s $t ] && bash tmp/bt47.sh $t $1_$r 1 2
done
