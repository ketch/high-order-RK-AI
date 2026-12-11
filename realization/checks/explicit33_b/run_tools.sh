#!/bin/bash
# run_tools.sh TAGS: forest test (seed 8191, 160 digits, through order 35) for each tag; logs in logs/
cd ~/rk_chk33_b
for T in "$@"; do F=methods/erk33_122_$T.txt; md5sum $F
  /usr/bin/time -v python3 -B forest_random.py $F 122 34 8191 160 > logs/forest_${T}_s8191.log 2> logs/forest_${T}_s8191.time
done; echo done
