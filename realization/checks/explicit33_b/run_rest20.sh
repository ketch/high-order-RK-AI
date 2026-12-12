#!/bin/bash
# run_rest20.sh: after the ODE job (PID given): removal tests of the tiny-z stages, local-error series of the other files
cd ~/rk_chk33_b; while kill -0 $1 2>/dev/null; do sleep 20; done
/usr/bin/time -v python3 -B zstages.py methods/s122_p33_exactA33t_1.txt 122 k16T1.json 54,57,59 54,57,59,41,47,52,58,61,70,100 11 > logs/z_A33t_1d.log 2> logs/z_A33t_1d.time
/usr/bin/time -v python3 -B zstages.py methods/s122_p33_exactA33t_2.txt 122 k16T1.json 54,57,59 54,57,59 12 > logs/z_A33t_2d.log 2> logs/z_A33t_2d.time
/usr/bin/time -v python3 -B zstages.py methods/s122_p33_exactA33u_1.txt 122 k16T2.json 44,54,59 44,54,59 13 > logs/z_A33u_1d.log 2> logs/z_A33u_1d.time
/usr/bin/time -v python3 -B local_series.py methods/s122_p33_exactA33u_1.txt 122 45 220 > logs/lser_A33u_1d.log 2> logs/lser_A33u_1d.time
echo done
