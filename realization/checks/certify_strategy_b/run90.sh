#!/bin/sh
# usage: sh run90.sh CORE WAITPID ZERO...   waits for WAITPID, then runs own.py with balls of radius 1e-90 for each zero
C=$1; P=$2; shift 2
while kill -0 $P 2>/dev/null; do sleep 10; done
for z in "$@"; do b=$(basename $z)
  /usr/bin/time -v taskset -c $C ~/rk_gamesearch/venv/bin/python -B own.py ../repo/moderate/$z.json open_$b.json 90 > own_${b}_90.log 2>&1
done
