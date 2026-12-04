#!/bin/bash
# Order-11 searcher, 2026-12-04: screening of 13 candidate 18-stage layouts (designs_hi.py sections (g) wave 2
# and (h); one 17-stage), starts 0-599 each, 32 workers on CPUs 8-39 (to be launched by the manager).
# Geodesic NS, reverse kernel, maxiters 3000; success = max|res| < 1e-9. Own code copy in ~/rk_search/o11s.
# Promotion criterion (calibrated on the 19-stage run: lob19 had 1.8% of starts below 1e-4, rad19 0.8%; the
# failed 18-stage (f) designs 0 of ~74,000): at least 2 starts below 1e-4, or any below 1e-6.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
OUT=~/rk_search/p11/o18_screen; mkdir -p $OUT
echo "launcher pid $$" > $OUT/pids.txt
cd ~/rk_search/o11s/search/structured_ns
PY=~/rk_search/venv/bin/python; J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
DES=(lob18_p11_o1233344_q5_seq451122345_u01 lob18_p11_o1233344_q5_seq351122345_u01 lob18_p11_o1233344_q5_seq341122345_u01
     rad18_p11_o1233344_q5_seq451122345_u01 rad18_p11_o12333444_q5_seq45112345_u01 rad18_p11_o12333444_q5_seq34112345_u01
     lob18_p11_o12333444_q5_seq45112345_u01 lob18_p11_o12333444_q5_seq34112345_u01
     lob18_p11_o123334_q4_seq1122334455 rad18_p11_o123334_q4_seq1122334455 lob17_p11_o12333_q4_seq1122334455
     lob18_p11_o123334_q4444444455_seq4511223345_u01 rad18_p11_o123334_q4444444455_seq4511223345_u01)
CPUS=($(seq 8 39)); NS=600
# exports in parallel, one CPU each; a design whose export fails is skipped (FAILED_<design>)
for i in "${!DES[@]}"; do
  taskset -c ${CPUS[$i]} nice -n 10 $PY -u export_design.py ${DES[$i]} $NS 3 --nojax --module=designs_hi > $OUT/export_${DES[$i]}.log 2>&1 &
done
wait
OK=(); for d in "${DES[@]}"; do
  n=$(wc -l < data/starts_$d.txt 2>/dev/null || echo 0)
  if [ "$n" = "$NS" ]; then OK+=($d); else echo "export failed ($n starts)" > $OUT/FAILED_$d; fi
done
CH=(); for ((k = 0; k < NS; k += 50)); do for d in "${OK[@]}"; do CH+=("$d $k"); done; done
for w in $(seq 0 31); do
  ( for ((i = w; i < ${#CH[@]}; i += 32)); do set -- ${CH[$i]}
      taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $1 $2 $(($2 + 50)) 3000 $OUT geo rev > $OUT/stdout_$1_$2.txt 2>&1
    done ) &
  echo "cpu ${CPUS[$w]} worker pid $!" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
