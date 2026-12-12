#!/bin/bash
# usage: trees.sh core "file stages order" ...   (own tree test of stored tableaux; 40 random trees per order)
D=$HOME/rk_cgpt_red38_a; core=$1; shift
ulimit -v 16777216
for job in "$@"; do
  set -- $job
  /usr/bin/time -f "%e s %M kB" taskset -c $core python3 -I $D/tableau_check.py $D/repo60/search/solutions/$1.txt $2 $3 40 $2 > $D/logs/trees_$1.log 2>&1
  echo "exit $? : $job : $(date)" >> $D/logs/trees_status_core$core.txt
done
