#!/bin/bash
# Run from this folder; needs copies of ../../parallel/p9/methods/s17_p9lin_d9_w22222222_complex_k18.txt, ../../parallel/methods/s19_p9lin_d10_w222222222_k38.txt and neg_real_k21.txt, neg_real_k25.txt here.
D=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$D"/ctrl_pos && python3 ../newton_a.py ../s19_p9lin_d10_w222222222_k38.txt 9 120 240 1 > newton_pos_k38.log 2>&1
cd "$D"/ctrl_neg && python3 ../newton_a.py ../neg_real_k21.txt 9 120 240 0 > newton_neg_k21.log 2>&1
cd "$D"/ctrl_neg && python3 ../newton_a.py ../neg_real_k25.txt 9 120 240 0 > newton_neg_k25.log 2>&1
