#!/bin/bash
# workstation, core 34 after job 2018039 (Lemma B + gains): survey of three more families (derivative conditions,
# small gap spaces); 16 GB virtual-memory cap; run in ~/h1_next_t1_b
cd ~/h1_next_t1_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid bash -c "while kill -0 2018039 2>/dev/null; do sleep 20; done; ulimit -v 16000000; for f in 'gapsmall 23 100' 'pmix 21 200' 'chaind 22 200'; do set -- \$f; taskset -c 34 python3 -B survey.py \$1 \$2 \$3 > logs/survey2_\$1_\$2.log 2>&1; done" < /dev/null > logs/job34c.out 2>&1 &
echo "$! core34 survey2 extra families (waits for 2018039)" >> pids.txt
