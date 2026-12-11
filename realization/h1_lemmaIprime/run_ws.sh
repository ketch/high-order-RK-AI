#!/bin/bash
# Workstation launch for the exact family tests (cores 63 and 7, one single-threaded process each, 16 GB cap each).
# Run from the folder that contains h1_lemmaIprime/ and checks/ (a copy of realization/ with only the needed files).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs
ulimit -v 16777216
nohup setsid taskset -c 63 bash -c 'python3 -B fam_exact.py backchain 8 13 2500 11 5 logs/fx_backchain.log; python3 -B fam_exact.py backward 7 12 800 15 5 logs/fx_backward.log' > logs/job63.out 2>&1 < /dev/null &
echo "core63 $!" >> pids.txt
nohup setsid taskset -c 7 bash -c 'python3 -B fam_exact.py backsharp 6 12 900 12 5 logs/fx_backsharp.log; python3 -B fam_exact.py pointmix 7 12 900 13 5 logs/fx_pointmix.log; python3 -B fam_exact.py sparsepoly 7 11 500 14 5 logs/fx_sparsepoly.log' > logs/job7.out 2>&1 < /dev/null &
echo "core7 $!" >> pids.txt
