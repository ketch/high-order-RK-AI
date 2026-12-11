#!/bin/bash
# workstation relaunch of the survey on core 33 with partial blocks in killable spaces too (survey.py v2); run in ~/h1_next_t1_b
cd ~/h1_next_t1_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid bash -c "ulimit -v 16000000; for f in 'node 11 150' 'chain 12 150' 'sharp 13 150' 'nodex 14 100' 'sparse 15 150' 'gap 16 80' 'node3 17 80' 'chain3 18 80'; do set -- \$f; taskset -c 33 python3 -B survey.py \$1 \$2 \$3 > logs/survey2_\$1_\$2.log 2>&1; done" < /dev/null > logs/job33b.out 2>&1 &
echo "$! core33 survey2" >> pids.txt
