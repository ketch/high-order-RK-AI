#!/bin/bash
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_check_parho_b
/usr/bin/time -v python3 ordercheck.py methods/s65_p17_d17_pipe_exact.txt 17 mod 5 > logs/mod_s65_p17_d17.log 2>&1
/usr/bin/time -v python3 ordercheck.py methods/s71_p18_d18_pipe_exact.txt 18 mod 5 > logs/mod_s71_p18_d18.log 2>&1
/usr/bin/time -v python3 ordercheck.py methods/s83_p19_d19_pipe_exact.txt 19 mod 4 --no-p1 > logs/mod_s83_p19_d19.log 2>&1
/usr/bin/time -v python3 ordercheck.py methods/s92_p20_d20_pipe_exact.txt 20 mod 3 --no-p1 > logs/mod_s92_p20_d20.log 2>&1
echo ALLDONE >> logs/mod_s92_p20_d20.log
