#!/bin/bash
# Order-11 designs that build only with structured2.incremental_point (cp_fallback="incr"): on each of
# the given CPUs, export one design (1000 starts, 3 fast-path references), then run starts 0-199 with
# geodesic NS, reverse kernel, maxiters 3000. Usage: run_new.sh CPU1 ... CPU8 (one CPU per design).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
ulimit -v 16000000
CPUS=("$@"); [ ${#CPUS[@]} -eq 8 ] || { echo "need 8 CPUs"; exit 1; }
DES=(lob17_p11_o12333_q4445555555_seq3451122345_u012
     lob17_p11_o12333_q4444455555_seq1234512345_u01234
     lob19_p11_o1233344_q4444455555_seq1234512345_u01234
     lob21_p11_o123334444_q5_seq3451122345_u012
     lob21_p11_o123334444_q5_seq1122334455
     lob23_p11_o123334444_q5_seq345112234515_u012
     lob24_p11_o1233344444_q5_seq345112234524_u012
     rad21_p11_o123334444_q5_seq3451122345_u012)
OUT=~/rk_search/p11/new; mkdir -p $OUT
echo "launcher pid $$ (process group $(ps -o pgid= $$))" > $OUT/pids.txt
cd ~/rk_search/search/structured_ns
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
for w in 0 1 2 3 4 5 6 7; do
  d=${DES[$w]}; c=${CPUS[$w]}
  ( taskset -c $c nice -n 10 ../../venv/bin/python -u export_design.py $d 1000 3 --nojax --module=designs_hi > $OUT/export_$d.log 2>&1 \
    && cp data/design_$d.json data/starts_$d.txt data/ref_$d.json $OUT/ \
    && taskset -c $c nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $d 0 200 3000 $OUT geo rev > $OUT/stdout_$d.txt 2>&1 ) &
  echo "$d cpu $c subshell pid $!" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
