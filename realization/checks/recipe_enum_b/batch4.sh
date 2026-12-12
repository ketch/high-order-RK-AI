#!/bin/bash
# after batch2: reruns of orders 30-32 with the relaxed Jacobi tolerance, then k15_s39_14 (dump and tree test)
J="$HOME/.juliaup/bin/julia -t1"
M=methods/realization
until grep -q "BATCH2 DONE" logs/batch2.log; do sleep 30; done
for f in $M/../search/solutions/s100_p30_certify30.txt:18 $M/../search/solutions/s107_p31_exactj31P_94.txt:19 $M/moderate/explicit32/methods/erk32_118_a.txt:20; do  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
  t=$(basename ${f%:*} .txt); $J prof_b.jl ${f%:*} span ${f#*:} > logs/span2_$t.log 2>&1
done
python3 -B dump_first.py first/k15_s39_14.json $M/../search/solutions/s39_p18_realization_first.txt first/k15_s39_14.tab > logs/dump_k15_s39_14.log 2>&1
$J tree_first_b.jl first/k15_s39_14.tab 384 2 > logs/tree_k15_s39_14.log 2>&1
echo BATCH4 DONE
