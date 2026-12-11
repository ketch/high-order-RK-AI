#!/bin/bash
# workstation launch (copied with core.py kills.py families.py survey.py to ~/h1Ip_a); cores 63 and 7, 16 GB cap each
cd ~/h1Ip_a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
q63='for f in chain pointmix sparse gapfam mono; do python3 -B survey.py $f 41 4 12 2000 11 3 relax > s_${f}_41.log 2>&1; done'
q7='for f in chain pointmix sparse gapfam mono; do python3 -B survey.py $f 53 4 13 2000 12 3 relax > s_${f}_53.log 2>&1; done'
nohup setsid taskset -c 63 bash -c "ulimit -v 16000000; $q63" > q63.out 2>&1 < /dev/null & echo $! >> pids.txt
nohup setsid taskset -c 7 bash -c "ulimit -v 16000000; $q7" > q7.out 2>&1 < /dev/null & echo $! >> pids.txt
