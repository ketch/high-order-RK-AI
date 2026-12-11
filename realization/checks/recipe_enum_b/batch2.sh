#!/bin/bash
# waits for batch1, then the tree test of k15_s39_1 (all trees through order 16), then exact-mode profiles
J="$HOME/.juliaup/bin/julia -t1"
until grep -q "BATCH1 DONE" logs/batch1.log; do sleep 30; done
$J tree_first_b.jl first/k15_s39_1.tab 384 1 > logs/tree_k15_s39_1.log 2>&1
M=methods/realization
while read f k; do
  t=$(basename $f .txt)
  $J prof_b.jl $f exact $k > logs/exact_$t.log 2>&1
done <<LIST
$M/moderate/explicit4/data/s32_p16_first.txt 11
$M/one_more/order17c/methods/s35_p17_first.txt 11
$M/one_more/order17b/methods/s36_p17_first.txt 11
$M/moderate/explicit18two/methods/s39_p18_first.txt 12
$M/moderate/explicit19two/methods/s43_p19_first.txt 12
$M/moderate/explicit20b/methods/s20_47_a.txt 13
$M/moderate/explicit20to22/methods/s21_52_a.txt 14
$M/moderate/explicit20to22/methods/s22_56_a.txt 14
LIST
echo BATCH2 DONE
