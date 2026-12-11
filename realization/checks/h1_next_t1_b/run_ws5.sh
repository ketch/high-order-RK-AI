#!/bin/bash
# workstation: split the rest of the survey. The core-33 loop (PID 2008558) is stopped after its current family
# (sparse, still running as SPARSEPID); then core 34 (after job 2033614) runs gap and node3, and core 33 (after the
# sparse process) runs chain3. 16 GB virtual-memory cap; run in ~/h1_next_t1_b with the sparse PID as argument.
cd ~/h1_next_t1_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
SP=$1
nohup setsid bash -c "while kill -0 2033614 2>/dev/null; do sleep 15; done; ulimit -v 16000000; taskset -c 34 python3 -B survey.py gap 16 80 > logs/survey2_gap_16.log 2>&1; taskset -c 34 python3 -B survey.py node3 17 80 > logs/survey2_node3_17.log 2>&1" < /dev/null > logs/job34d.out 2>&1 &
echo "$! core34 gap+node3 (waits for 2033614)" >> pids.txt
nohup setsid bash -c "while kill -0 $SP 2>/dev/null; do sleep 15; done; ulimit -v 16000000; taskset -c 33 python3 -B survey.py chain3 18 80 > logs/survey2_chain3_18.log 2>&1" < /dev/null > logs/job33c.out 2>&1 &
echo "$! core33 chain3 (waits for $SP)" >> pids.txt
