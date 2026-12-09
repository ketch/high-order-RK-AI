#!/bin/zsh
# Reruns the seven-stage depth-6 runs of depth_search_p6_s7.log (seed 1, logged start counts).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${0:A:h}
python3 rerun_depth_search.py 6 2,1,1,1,1 11 1 >| s7_a.log 2>&1 &
python3 rerun_depth_search.py 6 1,2,1,1,1 12 1 >| s7_b.log 2>&1 &
python3 rerun_depth_search.py 6 1,1,2,1,1 11 1 >| s7_c.log 2>&1 &
wait
python3 rerun_depth_search.py 6 1,1,1,2,1 13 1 >| s7_d.log 2>&1 &
python3 rerun_depth_search.py 6 1,1,1,1,2 14 1 >| s7_e.log 2>&1 &
wait
