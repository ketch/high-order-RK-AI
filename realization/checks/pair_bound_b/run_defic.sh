#!/bin/bash
cd ~/rk_checks/pair_bound_b/R/realization/checks/pair_bound_b || exit 1
ulimit -v 8000000
F1=$(ls ../../game_search/res/*.json | grep -v -e policy -e qnf -e qr10 -e qr11; ls ../../constants_diag/res2/*.json)
SUB="../../constants_diag/res2/wm30.json ../../constants_diag/res2/wm31.json ../../constants_diag/res2/wm33.json ../../constants_diag/res2/wm34.json ../../constants_diag/res2/wm36.json ../../game_search/res/s29_B20.json ../../game_search/res/mac29.json"
taskset -c $1 python3 -B deficiency_own.py $F1 --subset $SUB > logs/deficiency_own.log 2>&1
