#!/bin/bash
# span mode, kmax = claimed v + 3, all seeds of NOTES 9.1 (largest last)
J="$HOME/.juliaup/bin/julia -t1"
M=methods/realization
while read f k; do
  t=$(basename $f .txt)
  $J prof_b.jl $f span $k > logs/span_$t.log 2>&1
done <<LIST
methods/search/solutions/s13_p9_hpproj_khashin_j1.txt 7
$M/moderate/explicit4/data/s32_p16_first.txt 11
$M/one_more/order17c/methods/s35_p17_first.txt 11
$M/one_more/order17b/methods/s36_p17_first.txt 11
$M/moderate/explicit18two/methods/s39_p18_first.txt 12
$M/moderate/explicit19two/methods/s43_p19_first.txt 12
$M/moderate/explicit20b/methods/s20_47_a.txt 13
$M/moderate/explicit20to22/methods/s21_52_a.txt 14
$M/moderate/explicit20to22/methods/s22_56_a.txt 15
$M/moderate/explicit9/methods/erk23_60_a.txt 15
$M/moderate/explicit7/methods/erk24_65_a.txt 15
$M/moderate/explicit8/methods/erk25_71_a.txt 16
$M/moderate/explicit8/methods/erk26_76_a.txt 16
$M/moderate/explicit8/methods/erk27_83_a.txt 17
$M/moderate/explicit13/methods/erk28_88_a.txt 17
$M/moderate/explicit12/methods/erk29_94_a.txt 18
$M/moderate/explicit12/methods/erk30_100_a.txt 18
$M/moderate/explicit13/methods/erk31_107_a.txt 19
$M/moderate/explicit32/methods/erk32_118_a.txt 20
LIST
echo BATCH1 DONE
