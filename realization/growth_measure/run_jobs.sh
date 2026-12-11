#!/bin/bash
# usage: run_jobs.sh jobsfile "cores" memlimit_GB
# Runs the lines of jobsfile (shell commands) on the given cores, one worker per core, pinned,
# single-threaded, each worker under a memory cap. Worker PIDs go to jobsfile.pids.
JOBS=$1; CORES=$2; MEM=${3:-4}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
n=0; for c in $CORES; do n=$((n+1)); done
i=0
: > $JOBS.pids
for c in $CORES; do
  awk -v n=$n -v i=$i 'NR%n==i' $JOBS > $JOBS.w$c
  nohup setsid systemd-run --user --scope -p MemoryMax=${MEM}G taskset -c $c bash $JOBS.w$c > $JOBS.w$c.log 2>&1 < /dev/null &
  echo "$c $!" >> $JOBS.pids
  i=$((i+1))
done
