#!/bin/bash
cd ~/rk_chk34b/s20
P="python3 -B build_n_dig.py data/s20_47_e2_1.json data/s20_47_e2_1.first.json:data/s20_47_e2_B.seed"
$P out/s47_d80.txt > out/s47_d80.log 2>&1
DPS=112 DIG=110 $P out/s47_d110.txt > out/s47_d110.log 2>&1
DPS=150 DIG=140 $P out/s47_d140.txt > out/s47_d140.log 2>&1
echo END
