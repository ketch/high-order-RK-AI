#!/bin/bash
# Manager, 2026-12-03 evening (user approved): overnight 19-stage order-11 run, starts 1000-20999 of the two
# best 19-stage designs (best residuals 5.3e-8 and 8.8e-8 in starts 0-999). Separate copy of structured_ns so
# the existing exports are untouched. 40 workers on CPUs 8-39, 48-55; geodesic NS, reverse kernel, maxiters 3000.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=~/rk_search/p11/o19; mkdir -p $OUT
echo "launcher pid $$" > $OUT/pids.txt
SRC=~/rk_search/search/structured_ns; W=~/rk_search/search/structured_ns_o19
[ -d $W ] || cp -r $SRC $W
cd $W
DES=(rad19_p11_o12333444_q5_seq345112345_u012 lob19_p11_o1233344_q5_seq3451122345_u012)
for i in 0 1; do
  taskset -c $((8 + i)) ../../venv/bin/python -u export_design.py ${DES[$i]} 21000 3 --nojax --module=designs_hi > $OUT/export_${DES[$i]}.log 2>&1 &
done
wait
for d in "${DES[@]}"; do
  n=$(wc -l < data/starts_$d.txt)
  [ "$n" = "21000" ] || { echo "export failed for $d ($n starts)" > $OUT/FAILED; exit 1; }
done
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
CPUS=($(seq 8 39) $(seq 48 55))
for w in $(seq 0 39); do
  d=${DES[$((w % 2))]}; v=$((w / 2))          # 20 workers per design
  ( for ((k = 1000 + 100 * v; k < 21000; k += 2000)); do
      taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $d $k $((k + 100)) 3000 $OUT geo rev > $OUT/stdout_${d}_$k.txt 2>&1
    done ) &
  echo "cpu ${CPUS[$w]} worker pid $! design $d starts 1000+100*$v step 2000" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
