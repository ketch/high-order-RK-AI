#!/bin/bash
# after batch4: profile counts of orders 31, 32 with the cut placed in the gap above the noise, and without tiny-weight stages
J="$HOME/.juliaup/bin/julia -t1"
M=methods/realization/moderate
until grep -q "BATCH4 DONE" logs/batch4.log; do sleep 30; done
$J prof_b_v2.jl $M/../../search/solutions/s107_p31_exactj31P_94.txt span 18 400 1 1e-45 1e-40 > logs/span3_erk31_tau45.log 2>&1
$J prof_b_v2.jl $M/explicit32/methods/erk32_118_a.txt span 19 400 1 1e-60 1e-40 > logs/span3_erk32_tau60.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
$J prof_b_v2.jl $M/../../search/solutions/s107_p31_exactj31P_94.txt span 18 400 2 1e-45 1e-20 > logs/span3_erk31_tau45_live20.log 2>&1
$J prof_b_v2.jl $M/explicit32/methods/erk32_118_a.txt span 19 400 2 1e-60 1e-20 > logs/span3_erk32_tau60_live20.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
echo BATCH6 DONE
