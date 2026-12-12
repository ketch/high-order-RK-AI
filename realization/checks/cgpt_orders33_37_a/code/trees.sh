#!/bin/bash
# usage: trees.sh core "file stages order seed" ...
D=$HOME/rk_cgpt33_37_a; core=$1; shift
ulimit -v 16777216
for job in "$@"; do
  set -- $job
  taskset -c $core python3 -I $D/tableau_check.py $D/repo60/search/solutions/$1.txt $2 $3 40 $4 > $D/logs/trees_$1.log 2>&1
  echo "exit $? : $job" >> $D/logs/trees_status_core$core.txt
done
