#!/bin/bash
# launch_ck.sh CPU SEED IY JOIN: one checkpointed run of solve.py; PID appended to pids_ck.txt
cd ~/rk_explicit20both/explicit20both || exit 1
ulimit -v 4000000
echo $$ >> pids_ck.txt
exec taskset -c $1 env DPS=70 JOIN=$4 OMP_NUM_THREADS=1 python3 -u solve.py $2 $3 1000 out/zeros.jsonl > out/c$2_y$3_j$4.log 2>&1 < /dev/null
