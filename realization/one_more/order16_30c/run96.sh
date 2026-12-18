#!/bin/bash
# run96.sh: halves9 for (9,12) ends at q = 19 with a resident cap of 96 GB, then after19.sh; PID in pid_h19.txt
cd $HOME/rk_order16_30c
export N7=3 OMP_NUM_THREADS=1
nohup setsid systemd-run --user --scope -q -p MemoryMax=96G -p MemorySwapMax=0 taskset -c 48 bash -c "./halves9 19 8 15 3 enum/h19_3.txt && ./after19.sh > $HOME/rk_order16_30c/logs/after19.log 2>&1" > $HOME/rk_order16_30c/logs/h19_3.log 2>&1 < /dev/null &
echo "$! core 48 logs/h19_3.log halves9 19 (96G) then after19.sh" | tee -a pids.txt > pid_h19.txt
