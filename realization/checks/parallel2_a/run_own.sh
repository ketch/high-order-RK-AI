#!/bin/bash
# workstation: ~/rk_chk_par_a/chk ; launched with: nohup setsid taskset -c 11 ./run_own.sh > own_check2.log 2>&1 < /dev/null &
ulimit -v 4000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
M=../realization/parallel/methods
python3 own_check2.py 8 $(ls $M/s11_p8_d8_*.txt $M/s12_*.txt $M/s11_p8lin*.txt)
python3 own_check2.py 9 $M/s25_p9_d9_w33333333_k120.txt $M/s25_p9_d9_w33333333_k135.txt
