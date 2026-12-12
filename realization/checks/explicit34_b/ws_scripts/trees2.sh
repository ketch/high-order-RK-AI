#!/bin/bash
cd ~/rk_chk34b/w; JL="$HOME/.juliaup/bin/julia -t1"
for t in 1 59; do $JL treetest.jl rb/B34a_${t}_d110.txt 131 36 $((100+t)) 60 28 > logs/tree_B34a_${t}_d110.log 2>&1; done
echo END
