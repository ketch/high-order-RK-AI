#!/bin/bash
cd ~/rk_chk34b/w; JL="$HOME/.juliaup/bin/julia -t1"
$JL treetest.jl stored/ctl_erk33_122_A33t_1d.txt 122 35 7 40 28 > logs/tree_ctl33.log 2>&1
for t in 1 59; do $JL treetest.jl stored/erk34_131_B34a_${t}d.txt 131 36 $((100+t)) 60 28 > logs/tree_B34a_${t}d.log 2>&1; done
echo END
