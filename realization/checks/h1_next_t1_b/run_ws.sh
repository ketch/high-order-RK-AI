#!/bin/bash
# workstation launch (cores 33 and 34, one single-threaded process each, 16 GB virtual-memory cap); run in ~/h1_next_t1_b
cd ~/h1_next_t1_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs
nohup setsid bash -c "ulimit -v 16000000; for f in 'node 11 150' 'chain 12 150' 'sharp 13 150' 'nodex 14 100' 'sparse 15 150' 'gap 16 80' 'node3 17 80' 'chain3 18 80'; do set -- \$f; taskset -c 33 python3 -B survey.py \$1 \$2 \$3 > logs/survey_\$1_\$2.log 2>&1; done" < /dev/null > logs/job33.out 2>&1 &
echo "$! core33 survey" >> pids.txt
nohup setsid bash -c "ulimit -v 16000000; taskset -c 34 python3 -B sweep_t1.py x2 1 > logs/sweep_x2.log 2>&1; taskset -c 34 python3 -B sweep_t1.py x1 2 > logs/sweep_x1.log 2>&1; taskset -c 34 python3 -B sweep_t1.py x1rand 3 400 > logs/sweep_x1rand.log 2>&1" < /dev/null > logs/job34.out 2>&1 &
echo "$! core34 sweeps" >> pids.txt
