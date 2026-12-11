#!/bin/bash
cd ~/rk_chk_gs2_b/repl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
for s in 1 2; do echo "== seed $s"; timeout 1200 ~/rk_gamesearch2/venv/bin/python diag_dfs.py p20k8.json 8 20 $s; echo "exit $?"; done
