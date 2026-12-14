#!/bin/bash
# Workstation launcher: wait for orbits.json, then exclude all orbits at two sets of places.
# Set CPU_A, CPU_B, CPU_C to the assigned cores. Run detached:  nohup setsid bash run_exclusions.sh > ../logs/run_exclusions.out 2>&1 < /dev/null &
cd "$(dirname "$0")"
until grep -q "^time" ../logs/orbits.log; do sleep 10; done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16000000
taskset -c "${CPU_A:?set CPU_A}" ../venv/bin/python exclude_orbits.py 2003 > ../logs/exclude_2003.log 2>&1 &
echo $! >> ../pids.txt
taskset -c "${CPU_B:?set CPU_B}" ../venv/bin/python exclude_orbits.py 5003 > ../logs/exclude_5003.log 2>&1 &
echo $! >> ../pids.txt
taskset -c "${CPU_C:?set CPU_C}" ../venv/bin/python tests_controls.py 2003 > ../logs/tests_controls_2003.log 2>&1 &
echo $! >> ../pids.txt
wait
