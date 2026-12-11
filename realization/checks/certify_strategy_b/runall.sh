#!/bin/sh
# usage: sh runall.sh CORE ZERO1 ZERO2 ...   (ZERO = path below repo/moderate without .json); runs point and eps=60 for each
C=$1; shift
for z in "$@"; do b=$(basename $z)
  for m in point 60; do
    /usr/bin/time -v taskset -c $C ~/rk_gamesearch/venv/bin/python -B own.py ../repo/moderate/$z.json open_$b.json $m > own_${b}_$m.log 2>&1
  done
done
