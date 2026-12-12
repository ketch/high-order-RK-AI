#!/bin/bash
# extract the plays of the finish ends (orders 20-32), one after the other; methods copied to methods/
for x in "s47_p20_cgpt 20" "s52_p21_realization_a 21" "s56_p22_realization_a 22" "s60_p23_cgpt 23" "s65_p24_cgpt 24" "s71_p25_cgpt 25" "s76_p26_cgpt 26" "s83_p27_cgpt 27" "s88_p28_exactb28w_1 28" "s94_p29_certify29_c29s 29" "s100_p30_certify30 30" "s107_p31_exactj31P_94 31" "erk32_118_a 32"; do  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
  set -- $x
  venv/bin/python play.py methods/$1.txt $2 - 100 res2/play$2.json > logs/play$2.log 2>&1
done
