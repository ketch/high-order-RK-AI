#!/bin/bash
# span mode, kmax = claimed v + 3, all seeds of NOTES 9.1 (largest last)
J="$HOME/.juliaup/bin/julia -t1"
M=methods/realization
# removed 2026-12-12 (non-record methods; see realization/cleanup/METHODS.md): explicit4/data/s32_p16_first.txt, order17b/methods/s36_p17_first.txt, explicit32/methods/erk32_118_a.txt
while read f k; do
  t=$(basename $f .txt)
  $J prof_b.jl $f span $k > logs/span_$t.log 2>&1
done <<LIST
methods/search/solutions/s13_p9_hpproj_khashin_j1.txt 7
$M/moderate/explicit4/data/s32_p16_first.txt 11
$M/../search/solutions/s35_p17_realization_first.txt 11
$M/one_more/order17b/methods/s36_p17_first.txt 11
$M/../search/solutions/s39_p18_realization_first.txt 12
$M/../search/solutions/s43_p19_realization_first.txt 12
$M/../search/solutions/s47_p20_cgpt.txt 13
$M/../search/solutions/s52_p21_realization_a.txt 14
$M/../search/solutions/s56_p22_realization_a.txt 15
$M/../search/solutions/s60_p23_cgpt.txt 15
$M/../search/solutions/s65_p24_cgpt.txt 15
$M/../search/solutions/s71_p25_cgpt.txt 16
$M/../search/solutions/s76_p26_cgpt.txt 16
$M/../search/solutions/s83_p27_cgpt.txt 17
$M/../search/solutions/s88_p28_exactb28w_1.txt 17
$M/../search/solutions/s94_p29_certify29_c29s.txt 18
$M/../search/solutions/s100_p30_certify30.txt 18
$M/../search/solutions/s107_p31_exactj31P_94.txt 19
$M/moderate/explicit32/methods/erk32_118_a.txt 20
LIST
echo BATCH1 DONE
