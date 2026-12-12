#!/bin/bash
# workstation job 2: ChatGPT's 58-stage order-21 tableau, exact in Q(theta) (degree 8), orders 21 and 22
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16777216
echo "start $(date -u)"
python3 spancheck.py inputs/cgpt_s58_p21_nf.txt 21 --dims > logs/cgpt_s58_p21_exact_P21.log 2>&1
python3 spancheck.py inputs/cgpt_s58_p21_nf.txt 22 > logs/cgpt_s58_p21_exact_P22.log 2>&1
echo "end $(date -u)"
