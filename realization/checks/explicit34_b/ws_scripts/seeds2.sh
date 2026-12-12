#!/bin/bash
cd ~/rk_chk34b/s20
P="python3 -B build_n_dig.py data/s20_47_e2_1.json data/s20_47_e2_1.first.json:data/s20_47_e2_B.seed"
DPS=130 DIG=120 $P out/s47_d130.txt > out/s47_d130.log 2>&1
for t in d80 d110 d130 d140; do python3 -B ~/rk_chk34b/w/tools/forest_random.py out/s47_$t.txt 47 21 4711 200 > out/forest_s47_$t.log 2>&1; done
echo END
