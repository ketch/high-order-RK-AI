#!/bin/bash
# workstation, core 34 after the sweeps (PID 2000664) end: Lemma B on the sweep configurations, then the conditional
# stage bounds (gains_b.py in a copy of the needed repository files, gainsrepo/); 16 GB virtual-memory cap
cd ~/h1_next_t1_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid bash -c "while kill -0 2000664 2>/dev/null; do sleep 20; done; ulimit -v 16000000; taskset -c 34 python3 -B sweep_lemB.py logs/sweep_x2.log x2 > logs/sweep_lemB_x2.log 2>&1; taskset -c 34 python3 -B sweep_lemB.py logs/sweep_x1.log x1 > logs/sweep_lemB_x1.log 2>&1; cd gainsrepo/realization/checks/h1_next_t1_b; taskset -c 34 python3 -B gains_b.py 4 12 > ~/h1_next_t1_b/logs/gains_4_12.log 2>&1; taskset -c 34 python3 -B gains_b.py 5 12 > ~/h1_next_t1_b/logs/gains_5_12_ws.log 2>&1" < /dev/null > logs/job34b.out 2>&1 &
echo "$! core34 lemB+gains (waits for 2000664)" >> pids.txt
