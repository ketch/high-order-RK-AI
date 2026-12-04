#!/bin/bash
# Order-11 searcher, 2026-12-04 (PROPOSED; run only after the manager approves): 17-stage screen on the split-pair
# mechanism. Step 1 frees CPUs 26, 27, 32-39 in o18_long2 by stopping, by recorded PID, the worker loops of the
# weakest 18-stage variants (rad18 twin; lob18 seq3411225534, seq1522334415, seq2411335524, seq5112233445) and
# their running julia chunks. Step 2 exports 6 designs (designs_hi sections (i), (j)), 1000 starts each, and runs
# them in chunks of 50 with the fast driver on those 10 CPUs. Output ~/rk_search/p11/o17_screen.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export SNS_LINSOLVE=cqr SNS_DATA=~/rk_search/o11s_v2/search/structured_ns/data
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
OUT=~/rk_search/p11/o17_screen; mkdir -p $OUT
echo "launcher pid $$" > $OUT/pids.txt
CPUS=(26 27 32 33 34 35 36 37 38 39)
for c in "${CPUS[@]}"; do
  w=$(awk -v c=$c '$1 == "cpu" && $2 == c {print $5}' ~/rk_search/p11/o18_long2/pids.txt)
  [ -n "$w" ] || { echo "no o18_long2 worker recorded on cpu $c" > $OUT/FAILED; exit 1; }
  kids=$(ps -o pid= --ppid $w)
  kill $w
  for k in $kids; do ps -p $k -o args= | grep -q "ns_perf_driver.jl" && kill $k; done
  echo "stopped o18_long2 worker $w (children $kids) on cpu $c" >> $OUT/pids.txt
done
cd ~/rk_search/o11s_v2/search/structured_ns
PY=~/rk_search/venv/bin/python; J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
DES=(lob17_p11_o12333_q4444444455_seq4511223345_u01 lob17_p11_o12333_q4444444445_seq5112233445_u0
     lob17_p11_o123334_q444444455_seq411223345_u0 lob17_p11_o123334_q444444455_seq511223345_u0
     lob17_p11_o123334_q444444445_seq112233445 lob17_p11_o123333_q444444455_seq411223345_u0)
NS=1000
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
