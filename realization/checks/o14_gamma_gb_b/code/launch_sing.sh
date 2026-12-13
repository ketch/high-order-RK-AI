#!/bin/bash
# usage: launch_sing.sh NAME CPU MEMKB  -- runs Singular on NAME.sing in ~/rk_o14_gb_b, detached
cd ~/rk_o14_gb_b || exit 2
source ~/rk_o14proof5/env.sh
export LD_LIBRARY_PATH=$HOME/rk_proofcheck/sing/lib
nohup setsid bash -c "ulimit -v $3; exec taskset -c $2 $SINGULAR -q --no-rc $1.sing" > ~/rk_o14_gb_b/$1.log 2>&1 < /dev/null &
echo $! > ~/rk_o14_gb_b/$1.pid
