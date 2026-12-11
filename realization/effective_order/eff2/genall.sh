#!/bin/bash
cd ~/rk_effective/eff2/gen/eff2
g() { name=$1; shift; python3 gen_gform.py "$@" > ms/$name.ms 2> ms/$name.genlog; echo "$name $(cat ms/$name.genlog)"; }
g s5p6 5 6 stab
g s5p5d1 5 5 d1 stab
g s6p6d1_sl3 6 6 d1 stab slice=3
g s6p6_sl3 6 6 stab slice=3
g s6p6d1 6 6 d1 stab
g s7p7d1 7 7 d1 stab
g s7p7d1_rab 7 7 d1 stab rab
g s7p7 7 7 stab
g s7p7_rab 7 7 stab rab
g s7p7lin_d1_sl4 7 7 d1 stab slice=4 lin
g s8p8lin_d1 8 8 d1 stab lin
