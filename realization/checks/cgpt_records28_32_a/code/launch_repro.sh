#!/bin/bash
# Launch on the workstation: (1) unmodified run.sh of certify-records-28-32 (core 23), (2) unmodified run.sh of exact33-34 (core 24),
# both with a 16 GB virtual-memory cap. Then the keep variants (separate launches, see NOTES).
W=$HOME/rk_cgpt_rec2832_a; export WORK=$W; . $W/code/env.sh; mkdir -p $W/tmp $W/logs
cd $W
nohup setsid bash -c "ulimit -v 16777216; cd $W/repo && exec taskset -c 23 /usr/bin/time -v sh cgpt/certify-records-28-32/run.sh" > $W/logs/run_records_unmodified.log 2>&1 < /dev/null &
echo "records_unmodified $!" >> $W/pids.txt
nohup setsid bash -c "ulimit -v 16777216; cd $W/repo && exec taskset -c 24 /usr/bin/time -v sh cgpt/exact33-34/run.sh" > $W/logs/run_exact3334_unmodified.log 2>&1 < /dev/null &
echo "exact3334_unmodified $!" >> $W/pids.txt
