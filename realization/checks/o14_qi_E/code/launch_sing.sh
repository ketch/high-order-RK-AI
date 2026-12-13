#!/bin/bash
# launch_sing.sh CORE NAME SCRIPT(in lift/) : Singular run in lift/, memory cap 16G
cd $HOME/rk_o14_qi_E
core=$1; name=$2; script=$3
mkdir -p logs pids
nohup setsid bash -c "cd $HOME/rk_o14_qi_E/lift && exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 /usr/bin/time -v taskset -c $core $HOME/rk_proofcheck/sing/bin/Singular -q $script" > $HOME/rk_o14_qi_E/logs/$name.log 2>&1 < /dev/null &
echo $! > $HOME/rk_o14_qi_E/pids/$name.pid
