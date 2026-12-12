#!/bin/bash
# workstation job 6: ChatGPT's 56-stage order-21 and 62-stage order-22 tableaux, exact in Q(theta) (degree 8)
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16777216
echo "start $(date -u)"
# NOT RERUNNABLE since 2026-12-12: the inputs inputs/cgpt_s58_p21_nf.txt, cgpt_s56_p21_nf.txt, cgpt_s62_p22_nf.txt (non-record methods) were removed and cannot be regenerated; see realization/cleanup/METHODS.md
python3 spancheck.py inputs/cgpt_s56_p21_nf.txt 21 --dims > logs/cgpt_s56_p21_exact_P21.log 2>&1
python3 spancheck.py inputs/cgpt_s56_p21_nf.txt 22 > logs/cgpt_s56_p21_exact_P22.log 2>&1
python3 spancheck.py inputs/cgpt_s62_p22_nf.txt 22 --dims > logs/cgpt_s62_p22_exact_P22.log 2>&1
python3 spancheck.py inputs/cgpt_s62_p22_nf.txt 23 > logs/cgpt_s62_p22_exact_P23.log 2>&1
echo "end $(date -u)"
