#!/bin/bash
# workstation job 5: brute force over Q(g) (degree 8) for the certify18 (11,18) tableau through order 12
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16777216
echo "start $(date -u)"
/usr/bin/time -v python3 tests/run_alg_brute.py ../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt 12 > logs/certify18_brute.log 2>&1  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
echo "end $(date -u)"
