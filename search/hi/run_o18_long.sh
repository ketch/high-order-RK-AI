#!/bin/bash
# Order-11 searcher, 2026-12-04 (approved by the manager): long run on the first 18-stage success design
# lob18_p11_o123334_q4444444455_seq4511223345_u01 (starts 600-30599, 18 workers) and 7 close variants
# (designs_hi sections (g), (i); 2 workers each; rad18 twin from start 600, the others from 0).
# CPUs 8-39, geodesic NS, RevKernel2 ("rev" in the committed driver), maxiters 3000. Code copy ~/rk_search/o11s_v2.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
OUT=~/rk_search/p11/o18_long; mkdir -p $OUT
echo "launcher pid $$" > $OUT/pids.txt
cd ~/rk_search/o11s_v2/search/structured_ns
PY=~/rk_search/venv/bin/python; J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
OLD=~/rk_search/o11s/search/structured_ns/data
MAIN=lob18_p11_o123334_q4444444455_seq4511223345_u01
VAR=(rad18_p11_o123334_q4444444455_seq4511223345_u01 lob18_p11_o123333_q4444444455_seq4511223345_u01
     lob18_p11_o123334_q4444444455_seq3511224435_u01 lob18_p11_o123334_q4444444455_seq3411225534_u01
     lob18_p11_o123334_q4444444455_seq1522334415_u01 lob18_p11_o123334_q4444444455_seq2411335524_u01
     lob18_p11_o123334_q4444444445_seq5112233445_u0)
NMAIN=30600; NVAR=6000
taskset -c 8 nice -n 10 $PY -u export_design.py $MAIN $NMAIN 3 --nojax --module=designs_hi > $OUT/export_$MAIN.log 2>&1 &
for i in "${!VAR[@]}"; do
  taskset -c $((9 + i)) nice -n 10 $PY -u export_design.py ${VAR[$i]} $NVAR 3 --nojax --module=designs_hi > $OUT/export_${VAR[$i]}.log 2>&1 &
done
wait
# fail fast: the starts and the design (pivot plan) must match the screen's export for the designs run there
for d in $MAIN ${VAR[0]}; do
  cmp -s <(head -600 data/starts_$d.txt) $OLD/starts_$d.txt || { echo "starts differ from the screen for $d" > $OUT/FAILED; exit 1; }
  cmp -s data/design_$d.json $OLD/design_$d.json || { echo "design json differs from the screen for $d" > $OUT/FAILED; exit 1; }
done
[ "$(wc -l < data/starts_$MAIN.txt)" = "$NMAIN" ] || { echo "export failed for $MAIN" > $OUT/FAILED; exit 1; }
OKV=(); for d in "${VAR[@]}"; do
  if [ "$(wc -l < data/starts_$d.txt 2>/dev/null || echo 0)" = "$NVAR" ]; then OKV+=($d); else echo "export failed" > $OUT/FAILED_$d; fi
done
CPUS=($(seq 8 39))
for w in $(seq 0 17); do        # main design: chunks of 100 from 600, worker w takes every 18th chunk
  ( for ((k = 600 + 100 * w; k < NMAIN; k += 1800)); do
      taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $MAIN $k $((k + 100)) 3000 $OUT geo rev > $OUT/stdout_${MAIN}_$k.txt 2>&1
    done ) &
  echo "cpu ${CPUS[$w]} worker pid $! ($MAIN)" >> $OUT/pids.txt
done
for i in "${!OKV[@]}"; do      # variants: 2 workers each
  d=${OKV[$i]}; k0=0; [ $i = 0 ] && [ "$d" = "${VAR[0]}" ] && k0=600
  for h in 0 1; do
    w=$((18 + 2 * i + h))
    ( for ((k = k0 + 100 * h; k < NVAR; k += 200)); do
        taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $d $k $((k + 100)) 3000 $OUT geo rev > $OUT/stdout_${d}_$k.txt 2>&1
      done ) &
    echo "cpu ${CPUS[$w]} worker pid $! ($d)" >> $OUT/pids.txt
  done
done
wait
echo done > $OUT/ALL_DONE
