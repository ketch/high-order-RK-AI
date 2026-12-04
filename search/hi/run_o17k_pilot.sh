#!/bin/bash
# Order-11 searcher, 2026-12-04: pilot of designs_hi section (k) (17 stages, 5-stage openings keeping the order-4
# stage), 1500 starts each, fast driver, on CPUs 26, 27, 32-39 (granted by the manager for pilots).
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export SNS_LINSOLVE=cqr SNS_DATA=~/rk_search/o11s_v2/search/structured_ns/data
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
OUT=~/rk_search/p11/o17k_pilot; mkdir -p $OUT
echo "launcher pid $$" > $OUT/pids.txt
CPUS=(26 27 32 33 34 35 36 37 38 39)
cd ~/rk_search/o11s_v2/search/structured_ns
PY=~/rk_search/venv/bin/python; J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
DES=(lob17_p11_o12334_q4444444455_seq4511223345_u01 lob17_p11_o12234_q4444444455_seq4511223345_u01)
NS=1500
for i in "${!DES[@]}"; do
  taskset -c ${CPUS[$i]} nice -n 10 $PY -u export_design.py ${DES[$i]} $NS 3 --nojax --module=designs_hi > $OUT/export_${DES[$i]}.log 2>&1 &
done
wait
OK=(); for d in "${DES[@]}"; do
  if [ "$(wc -l < data/starts_$d.txt 2>/dev/null || echo 0)" = "$NS" ]; then OK+=($d); else echo "export failed" > $OUT/FAILED_$d; fi
done
CH=(); for ((k = 0; k < NS; k += 50)); do for d in "${OK[@]}"; do CH+=("$d $k"); done; done
for w in "${!CPUS[@]}"; do
  ( for ((i = w; i < ${#CH[@]}; i += ${#CPUS[@]})); do set -- ${CH[$i]}
      taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ../perf/ns_perf_driver.jl $1 $2 $(($2 + 50)) 3000 $OUT geo fast > $OUT/stdout_$1_$2.txt 2>&1
    done ) &
  echo "cpu ${CPUS[$w]} worker pid $!" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
