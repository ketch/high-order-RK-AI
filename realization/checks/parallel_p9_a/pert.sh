#!/bin/bash
# Run from this folder; needs copies of ../../parallel/p9/methods/s17_p9lin_d9_w22222222_complex_k18.txt, ../../parallel/methods/s19_p9lin_d10_w222222222_k38.txt and neg_real_k21.txt, neg_real_k25.txt here.
D=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$D"/pert_small && EPS=1e-30,1e-15,1e-8 SKIPRANK=1 PSTEPS=10 python3 ../newton_a.py ../s17_p9lin_d9_w22222222_complex_k18.txt 9 320 320 2 > pert_k18.log 2>&1
cd "$D"/pert_small && EPS=1e-30,1e-15,1e-8 SKIPRANK=1 PSTEPS=10 python3 ../newton_a.py ../s19_p9lin_d10_w222222222_k38.txt 9 240 240 2 > pert_k38.log 2>&1
