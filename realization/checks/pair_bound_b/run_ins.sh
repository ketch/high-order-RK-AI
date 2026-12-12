#!/bin/bash
# run_ins.sh CORE: insertion sample (author's construction code, own analysis), then pair_data on the dumped systems
cd ~/rk_checks/pair_bound_b/R/realization/checks/pair_bound_b || exit 1
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
C=$1
taskset -c $C ~/rk_gamesearch2/venv/bin/python -B ins_sample.py ../../constants_diag/res2/wm22.json 11 ins "3 10 20 30 40 50 60 70 80 90" > logs/ins_wm22.log 2>&1
taskset -c $C ~/rk_gamesearch2/venv/bin/python -B ins_sample.py ../../game_search/res/s24_B20.json 12 ins "5 20 40 60 80 100" > logs/ins_s24.log 2>&1
taskset -c $C ~/rk_gamesearch2/venv/bin/python -B ins_sample.py ../../game_search/res/mac20.json 13 ins "10 30 50 70" --earlier > logs/ins_mac20.log 2>&1
taskset -c $C python3 -B pair_data.py logs/pair_data_ins.json ins/*.json > logs/pair_data_ins.log 2>&1
