#!/bin/bash
# run_ws.sh: workstation jobs of check A (cores 13, 14, 15; one process per core; 16 GB cap each).  Run from the copy root.
R=$(cd "$(dirname "$0")/../../.." && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $R/realization/constants_diag && g++ -O2 -std=c++17 -o count_big count_big.cpp -lpthread || exit 1
L=$R/realization/checks/constants_diag_a/logs; mkdir -p $L
BIN=$R/realization/constants_diag/count_big
nohup setsid bash -c "ulimit -v 16000000; cd $R/realization/checks/constants_diag_a && for s in stored thm11 stored12 none; do taskset -c 13 /usr/bin/time -f \"\$s %e s, max RSS %M KB\" python3 -B mybounds.py $BIN \$s 80 2500 $L/my_\${s}.json; done" > $L/ws_core13.log 2>&1 < /dev/null &
echo $! >> $L/pids.txt
nohup setsid bash -c "ulimit -v 16000000; cd $R/realization/constants_diag && taskset -c 14 /usr/bin/time -f '%e s, max RSS %M KB' python3 -B test_cpp.py $BIN 24" > $L/ws_test_cpp24.log 2>&1 < /dev/null &
echo $! >> $L/pids.txt
nohup setsid bash -c "ulimit -v 16000000; cd $R/realization/constants_diag && taskset -c 15 python3 -B test_big.py > $L/ws_test_big.log 2>&1; taskset -c 15 python3 -B control.py > $L/ws_control.log 2>&1; mkdir -p res; for s in stored thm11; do taskset -c 15 python3 -B bounds_big.py \$s 80 2500 res/\${s}_S80_K2500.json 0 ./count_big; done" > $L/ws_core15.log 2>&1 < /dev/null &
echo $! >> $L/pids.txt
