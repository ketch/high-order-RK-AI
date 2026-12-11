#!/bin/bash
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_check_parho_b
while kill -0 2087890 2>/dev/null; do sleep 5; done
/usr/bin/time -v python3 ordercheck.py methods/s57_p16_d16_pipe_exact.txt 16 crt > logs/crt_s57_p16_d16.log 2>&1
/usr/bin/time -v python3 ordercheck.py methods/s65_p17_d17_pipe_exact.txt 17 crt --split=0/2 > logs/crt_s65_p17_d17_part0.log 2>&1
echo ALLDONE >> logs/crt_s65_p17_d17_part0.log
