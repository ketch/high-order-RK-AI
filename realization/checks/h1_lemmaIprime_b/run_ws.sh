#!/bin/bash
# Workstation launch (cores 33 and 34, one single-threaded process each, 16 GB cap each).
# Run from checks/h1_lemmaIprime_b/ in a copy that also has checks/h1_b/run_fam.py and lemi.py.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs
ulimit -v 16777216
F="python3 -B fam_x.py"
# replicas of the note's seven runs (same generator arguments), with my exact levels and levels mod 41
nohup setsid taskset -c 33 bash -c "$F backchain 8 13 651 11 5 logs/fx_backchain_s11.log 41; $F backchain 8 12 500 41 4 logs/fx_backchain_s41.log 41; $F pointmix 7 12 220 13 5 logs/fx_pointmix_s13.log 41; $F sparsepoly 7 11 120 14 5 logs/fx_sparsepoly_s14.log 41; $F algchain 7 12 600 71 5 logs/fx_algchain_s71.log 41" > logs/job33.out 2>&1 < /dev/null &
echo "core33 $!" >> pids.txt
nohup setsid taskset -c 34 bash -c "$F backsharp 6 12 272 12 5 logs/fx_backsharp_s12.log 41; $F backsharp 6 12 400 42 4 logs/fx_backsharp_s42.log 41; $F backward 7 12 150 15 5 logs/fx_backward_s15.log 41; $F backchain 12 14 400 101 5 logs/fx_backchain_s101_b5.log 41" > logs/job34.out 2>&1 < /dev/null &
echo "core34 $!" >> pids.txt
