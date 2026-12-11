#!/bin/bash
# Second workstation queue (cores 33, 34): starts on each core when the first queue (run_ws.sh) on that core has finished.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16777216
P33=$(awk '/core33/{print $2}' pids.txt | head -1); P34=$(awk '/core34/{print $2}' pids.txt | head -1)
F="python3 -B lemma_fam.py"
nohup setsid taskset -c 33 bash -c "while kill -0 $P33 2>/dev/null; do sleep 20; done; $F backchain 8 12 250 201 2 logs/lf_backchain_s201.log; $F algchain 7 11 150 202 2 logs/lf_algchain_s202.log" > logs/job33b.out 2>&1 < /dev/null &
echo "core33b $!" >> pids.txt
nohup setsid taskset -c 34 bash -c "while kill -0 $P34 2>/dev/null; do sleep 20; done; $F backsharp 6 12 200 203 2 logs/lf_backsharp_s203.log; $F pointmix 7 11 150 204 2 logs/lf_pointmix_s204.log; python3 -B b5_search.py 7 60 logs/b5_search_s7.log" > logs/job34b.out 2>&1 < /dev/null &
echo "core34b $!" >> pids.txt
