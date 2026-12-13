#!/bin/bash
# Launch the branch-2 rerun on the workstation copy (run from the check folder there).
base=$HOME/rk_chk_o14b2_a
export PKG_CONFIG_PATH=$HOME/rk_msolve/env/lib/pkgconfig
export LD_LIBRARY_PATH=$HOME/rk_msolve/env/lib
export LIMIT_SCALE=${LIMIT_SCALE:-3}
cpu=${1:?cpu}
nohup setsid bash -c "cd $base && exec systemd-run --user --scope -p MemoryMax=8G -p MemorySwapMax=0 taskset -c $cpu /usr/bin/time -v sh $base/code/run_branch2.sh $base/src/order14-24" > $base/logs/branch2_run.log 2>&1 < /dev/null &
echo $! > $base/pids_branch2.txt
