#!/bin/bash
# run_rest19.sh: after the forest tests (PID given): first-part checks, removal tests, local-error series
cd ~/rk_chk33_b; while kill -0 $1 2>/dev/null; do sleep 20; done
md5sum methods/* fp_check.py zstages.py local_series.py
/usr/bin/time -v python3 -B fp_check.py methods/erk32_115_Z32s_231d.txt 115 61 15 3 150 30 > logs/fp_ctl115_K15.log 2> logs/fp_ctl115_K15.time
/usr/bin/time -v python3 -B fp_check.py methods/erk33_122_A33t_1d.txt 122 68 16 5 150 30 > logs/fp_A33t_1d_K16.log 2> logs/fp_A33t_1d_K16.time
/usr/bin/time -v python3 -B fp_check.py methods/erk33_122_A33u_1d.txt 122 68 16 7 150 30 > logs/fp_A33u_1d_K16.log 2> logs/fp_A33u_1d_K16.time
/usr/bin/time -v python3 -B local_series.py methods/erk33_122_A33t_1d.txt 122 45 220 > logs/lser_A33t_1d.log 2> logs/lser_A33t_1d.time
echo done
