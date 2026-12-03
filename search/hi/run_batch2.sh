#!/bin/bash
# Order-11 batch, second launch (manager-approved run). run_batch.sh stopped because the re-export with
# the sequential builder (cp_method="seq") picked different pivot entries in some rows (same constraints).
# This runs the new exports (data/*_lob17..., *_lob18..., 4200 starts each, already written) on starts
# 0-3999, 8 CPUs per design (32-43, 50-53), geodesic NS, reverse kernel, maxiters 3000, nice 10.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=~/rk_search/p11; OUT=$P/batch2; mkdir -p $OUT
cd ~/rk_search/search/structured_ns
D1=lob17_p11_o12333_q4_seq3451122345_u012
D2=lob18_p11_o123334_q4445555555_seq3451122345_u012
mkdir -p $OUT/export
for d in $D1 $D2; do cp data/design_$d.json data/starts_$d.txt data/ref_$d.json $OUT/export/; done
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
CPUS=(32 33 34 35 36 37 38 39 40 41 42 43 50 51 52 53)
for w in 0 1 2 3 4 5 6 7; do
  k0=$((500*w)); k1=$((k0 + 500))
  taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $D1 $k0 $k1 3000 $OUT geo rev > $OUT/stdout_d1_$w.txt 2>&1 &
  taskset -c ${CPUS[$((w+8))]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $D2 $k0 $k1 3000 $OUT geo rev > $OUT/stdout_d2_$w.txt 2>&1 &
done
wait
echo done > $OUT/ALL_DONE
