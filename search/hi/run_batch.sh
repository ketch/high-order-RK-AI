#!/bin/bash
# Order-11 batch (manager-approved): geodesic NS, reverse kernel, maxiters 3000, starts 200-4199 of
# lob17 and lob18, 8 CPUs each (32-43, 50-53), nice 10, memory caps.
# 1) waits for the design probes (PROBE_DONE); 2) re-exports both designs with 4200 starts and checks
# that the design JSON (pivot plan, offsets) is unchanged from the pilot export (else stops: FAILED file);
# 3) runs the batch. Writes ~/rk_search/p11/batch/ALL_DONE at the end.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
P=~/rk_search/p11; OUT=$P/batch; mkdir -p $OUT
until [ -f $P/PROBE_DONE ]; do sleep 30; done
cd ~/rk_search/search/structured_ns
D1=lob17_p11_o12333_q4_seq3451122345_u012
D2=lob18_p11_o123334_q4445555555_seq3451122345_u012
mkdir -p $OUT/pilot_export
for d in $D1 $D2; do
  cp data/design_$d.json data/starts_$d.txt $OUT/pilot_export/
done
taskset -c 32 nice -n 10 ../../venv/bin/python -u export_design.py $D1 4200 3 --nojax --module=designs_hi > $OUT/export_d1.log 2>&1 &
taskset -c 33 nice -n 10 ../../venv/bin/python -u export_design.py $D2 4200 3 --nojax --module=designs_hi > $OUT/export_d2.log 2>&1 &
wait
for d in $D1 $D2; do
  if ! cmp -s data/design_$d.json $OUT/pilot_export/design_$d.json; then
    echo "design JSON of $d changed after re-export; batch not started" > $OUT/FAILED; exit 1
  fi
  if ! cmp -s <(head -2000 data/starts_$d.txt) $OUT/pilot_export/starts_$d.txt; then
    echo "first 2000 starts of $d changed after re-export; batch not started" > $OUT/FAILED; exit 1
  fi
done
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
CPUS=(32 33 34 35 36 37 38 39 40 41 42 43 50 51 52 53)
for w in 0 1 2 3 4 5 6 7; do
  k0=$((200 + 500*w)); k1=$((k0 + 500))
  taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $D1 $k0 $k1 3000 $OUT geo rev > $OUT/stdout_d1_$w.txt 2>&1 &
  taskset -c ${CPUS[$((w+8))]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $D2 $k0 $k1 3000 $OUT geo rev > $OUT/stdout_d2_$w.txt 2>&1 &
done
wait
echo done > $OUT/ALL_DONE
