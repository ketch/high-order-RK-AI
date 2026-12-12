#!/bin/bash
D=$HOME/rk_cgpt33_37_a
nohup setsid $D/launch.sh 60 "sh cgpt/order33/run.sh 127" "sh cgpt/order33/run.sh 128" > $D/logs/l60.out 2>&1 < /dev/null & echo $! >> $D/pids.txt
nohup setsid $D/launch.sh 61 "sh cgpt/order34/run.sh" "sh cgpt/order35/run.sh" > $D/logs/l61.out 2>&1 < /dev/null & echo $! >> $D/pids.txt
nohup setsid $D/launch.sh 62 "sh cgpt/order36/run.sh" > $D/logs/l62.out 2>&1 < /dev/null & echo $! >> $D/pids.txt
nohup setsid $D/launch.sh 63 "sh cgpt/order37/run.sh" > $D/logs/l63.out 2>&1 < /dev/null & echo $! >> $D/pids.txt
