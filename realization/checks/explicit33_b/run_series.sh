#!/bin/bash
# run_series.sh TAGS: series test with the random systems 13, 14, 15 and 170 digits, orders 1..35
cd ~/rk_chk33_b
for T in "$@"; do F=methods/erk33_122_$T.txt; md5sum $F
  /usr/bin/time -v python3 -B series_sys.py $F 122 34 13,14,15 170 > logs/series_${T}_131415.log 2> logs/series_${T}_131415.time
done; echo done
