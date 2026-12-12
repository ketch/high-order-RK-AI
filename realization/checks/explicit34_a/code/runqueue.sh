#!/bin/bash
# runqueue.sh QUEUEFILE: lines "NAME [VAR=value ...] command args..."; runs in ~/rk_chk_e34a; never overwrites a log
W=$HOME/rk_chk_e34a; cd $W || exit 1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
export JULIA_DEPOT_PATH=$W/depot:$HOME/rk_chk_cgpt3337_b/depot:$HOME/rk_certnum/depot
JL="$HOME/.juliaup/bin/julia --project=$W/env -t1"
while read -r name cmd; do
  [ -z "$name" ] && continue; case "$name" in \#*) continue;; esac
  if [ -e logs/$name.log ]; then echo "skip $name: log exists"; continue; fi
  cmd=${cmd//JL/$JL}
  echo "$(date +%FT%T) start $name: $cmd"
  /usr/bin/time -v -o logs/$name.time env $cmd > logs/$name.log 2>&1
  echo "$(date +%FT%T) end $name exit $?"
done < "$1"
echo "$(date +%FT%T) queue done"
