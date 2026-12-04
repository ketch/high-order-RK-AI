#!/bin/bash
# Order-11 searcher, 2026-12-04: pilot of the section-(g) designs of designs_hi.py (18 stages, split-pair
# stage order 4). One design per CPU on CPUs 58-63 (assigned by the manager for pilots): export 2000 starts,
# then starts 0-199 with geodesic NS, reverse kernel, maxiters 3000. Own code copy in ~/rk_search/o11s
# (rsync of search/*.py, search/structured_ns/*.{py,jl}, analysis/eval_scaling/*.jl from the laptop).
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
OUT=~/rk_search/p11/o18g_pilot; mkdir -p $OUT
echo "launcher pid $$" > $OUT/pids.txt
cd ~/rk_search/o11s/search/structured_ns
PY=~/rk_search/venv/bin/python; J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
DES=(lob18_p11_o123334_q4444444555_seq3451122345_u012 rad18_p11_o123334_q4444444555_seq3451122345_u012
     lob18_p11_o123333_q4444444555_seq3451122345_u012 rad18_p11_o123333_q4444444555_seq3451122345_u012
     lob18_p11_o123334_q5554444555_seq3451122345_u012 rad18_p11_o123334_q5554444555_seq3451122345_u012)
CPUS=(58 59 60 61 62 63)
for w in 0 1 2 3 4 5; do
  d=${DES[$w]}; c=${CPUS[$w]}
  ( taskset -c $c nice -n 10 $PY -u export_design.py $d 2000 3 --nojax --module=designs_hi > $OUT/export_$d.log 2>&1
    n=$(wc -l < data/starts_$d.txt)
    [ "$n" = "2000" ] || { echo "export failed for $d ($n starts)" > $OUT/FAILED_$d; exit 1; }
    for k in 0 100; do
      taskset -c $c nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $d $k $((k + 100)) 3000 $OUT geo rev > $OUT/stdout_${d}_$k.txt 2>&1
    done
    echo done > $OUT/DONE_$d ) &
  echo "cpu $c worker pid $!" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
