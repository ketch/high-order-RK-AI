#!/bin/bash
# Long runs of tail12.cpp (one core each, less than 1 GB; memory cap 16 GB). Build and run outside the repository.
#   for p in 13 17 19 23; do g++ -w -O3 -march=native -std=c++17 -DP=$p tail12.cpp -o t$p; done; mkdir -p logs
ulimit -v 16000000
case $1 in
A)      # case A, all openings: dim F_4 = 3 (m7) and dim F_4 = 4 (m8)
  for p in 13 17 19 23; do PRUNE=1 V=1 SPLIT=2 ./t$p m7 0 1 2 2 3 2 3000000 > logs/A_m7_$p.log; PRUNE=1 V=1 SPLIT=2 ./t$p m8 0 1 1 2 3 2 3000000 > logs/A_m8_$p.log; done;;
pairA)  # case A, type A, every v and u after stage 10
  for p in 13 17; do FIRST=0 PRUNE=1 HIST=13 ./t$p pair 0 0 0 2 3 2 1000000 > logs/A_pairA_$p.log; done;;
BCD)    # cases B, C, D and controls, random thinning, at most 15 minutes each
  run(){ P=$1; st=$2; name=$3; sd=$4; shift 4; out=logs/S_${name}_${st}_${P}_$sd.log; PRUNE=1 PER=8 KEEP=600 SEED=$sd timeout 900 ./t$P $st 0 "$@" 100000 > $out
    echo "$name P=$P $st n5..n9 = $* seed $sd: $(tail -1 $out); $(grep 'starts by' $out)" >> logs/S_summary.log; }
  for sd in 1 2; do for P in 13 17; do
    run $P m7 B $sd 1 2 3 2 2; run $P m7 C $sd 1 3 2 2 2; run $P m7 D $sd 2 2 2 2 2; run $P m8 B $sd 1 1 3 2 2; run $P m8 C $sd 1 2 2 2 2; run $P m8 D $sd 2 1 2 2 2
    run $P m7 Bctl $sd 1 2 3 3 3; run $P m7 Cctl $sd 1 3 2 2 4; run $P m7 Dctl $sd 2 2 2 3 3; run $P m8 Bctl $sd 1 1 3 3 3; run $P m8 Cctl $sd 1 2 2 3 3; run $P m8 Dctl $sd 2 1 2 3 3
  done; done;;
esac
