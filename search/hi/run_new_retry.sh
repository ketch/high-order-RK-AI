#!/bin/bash
# Pilots (starts 0-199) of the three order-11 designs whose run_new.sh drivers stopped at the reference
# check (last reference point badly conditioned); the exports in data/ are reused. CPUs 11, 13, 46.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
OUT=~/rk_search/p11/new
cd ~/rk_search/search/structured_ns
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
echo "retry launcher pid $$" >> $OUT/pids.txt
for x in "11 lob21_p11_o123334444_q5_seq3451122345_u012" "13 lob23_p11_o123334444_q5_seq345112234515_u012" "46 lob24_p11_o1233344444_q5_seq345112234524_u012"; do
  set -- $x
  taskset -c $1 nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $2 0 200 3000 $OUT geo rev > $OUT/stdout_$2.txt 2>&1 &
  echo "$2 cpu $1 pid $!" >> $OUT/pids.txt
done
wait
echo done > $OUT/RETRY_DONE
