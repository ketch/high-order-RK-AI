#!/bin/bash
# waits for batch1, then the tree test of k15_s39_1 (all trees through order 16), then exact-mode profiles
J="$HOME/.juliaup/bin/julia -t1"
until grep -q "BATCH1 DONE" logs/batch1.log; do sleep 30; done
$J tree_first_b.jl first/k15_s39_1.tab 384 1 > logs/tree_k15_s39_1.log 2>&1
M=methods/realization
# removed 2026-12-12 (non-record methods; see realization/cleanup/METHODS.md): explicit4/data/s32_p16_first.txt, order17b/methods/s36_p17_first.txt
while read f k; do
  t=$(basename $f .txt)
  $J prof_b.jl $f exact $k > logs/exact_$t.log 2>&1
done <<LIST
$M/moderate/explicit4/data/s32_p16_first.txt 11
$M/../search/solutions/s35_p17_realization_first.txt 11
$M/one_more/order17b/methods/s36_p17_first.txt 11
$M/../search/solutions/s39_p18_realization_first.txt 12
$M/../search/solutions/s43_p19_realization_first.txt 12
$M/../search/solutions/s47_p20_cgpt.txt 13
$M/../search/solutions/s52_p21_realization_a.txt 14
$M/../search/solutions/s56_p22_realization_a.txt 14
LIST
echo BATCH2 DONE
