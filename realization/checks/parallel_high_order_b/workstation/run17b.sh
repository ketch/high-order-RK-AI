#!/bin/bash
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_check_parho_b
while kill -0 2082773 2>/dev/null; do sleep 5; done
/usr/bin/time -v python3 ordercheck.py methods/s65_p17_d17_pipe_exact.txt 17 crt --split=1/2 > logs/crt_s65_p17_d17_part1.log 2>&1
echo ALLDONE >> logs/crt_s65_p17_d17_part1.log
