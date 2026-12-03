#!/bin/bash
# Order 11 with 19-20 stages (designs_hi section (e), cp_method="incr"): on each CPU, wait for the job
# that currently uses it (pid), then export the design (1000 starts, 3 references) and run starts 0-199
# (geodesic NS, reverse kernel, maxiters 3000). Output ~/rk_search/p11/small/.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
ulimit -v 16000000
OUT=~/rk_search/p11/small; mkdir -p $OUT
echo "launcher pid $$ (process group $(ps -o pgid= $$))" > $OUT/pids.txt
cd ~/rk_search/search/structured_ns
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
JOBS=("13 0 rad20_p11_o12333444_q5_seq3451122345_u012"
      "46 0 rad19_p11_o1233344_q5_seq3451122345_u012"
      "9 2725269 rad20_p11_o123334444_q5_seq345122345_u012"
      "10 2725271 rad19_p11_o12333444_q5_seq345122345_u012"
      "11 2731567 rad19_p11_o123334444_q5_seq34512345_u012"
      "12 2725274 lob20_p11_o12333444_q5_seq3451122345_u012"
      "47 2725281 rad20_p11_o123334444_q5_seq345112345_u012"
      "8 2738894 lob19_p11_o1233344_q5_seq3451122345_u012")
for job in "${JOBS[@]}"; do
  set -- $job; c=$1; w=$2; d=$3
  ( while [ $w -ne 0 ] && kill -0 $w 2>/dev/null; do sleep 30; done
    taskset -c $c nice -n 10 ../../venv/bin/python -u export_design.py $d 1000 3 --nojax --module=designs_hi > $OUT/export_$d.log 2>&1 \
    && cp data/design_$d.json data/starts_$d.txt data/ref_$d.json $OUT/ \
    && taskset -c $c nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $d 0 200 3000 $OUT geo rev > $OUT/stdout_$d.txt 2>&1 ) &
  echo "$d cpu $c subshell pid $! (waits for $w)" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
