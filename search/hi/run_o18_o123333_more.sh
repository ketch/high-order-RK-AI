#!/bin/bash
# Order-11 searcher, 2026-12-04 (manager's rebalance): 4 more workers on lob18_p11_o123333_q4444444455_seq4511223345_u01,
# starts 6000-29999 (o18_long2 covers 0-5999), CPUs 16-19, fast driver. Separate data dir data2 (30000 starts);
# fail fast unless its first 6000 starts and the design json equal the o18_long2 export.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu SNS_LINSOLVE=cqr
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
OUT=~/rk_search/p11/o18_long2; D=lob18_p11_o123333_q4444444455_seq4511223345_u01; NS=30000
cd ~/rk_search/o11s_v2/search/structured_ns
OLD=$PWD/data; NEW=$PWD/data2; mkdir -p $NEW
PY=~/rk_search/venv/bin/python; J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
echo "o123333_more launcher pid $$" >> $OUT/pids_more.txt
# export_design.py writes to ./data, so export from a scratch copy whose data/ is data2
SC=~/rk_search/o11s_v2/search/structured_ns_x; mkdir -p $SC; cp export_design.py $SC/; ln -sfn $NEW $SC/data
(cd $SC && taskset -c 16 nice -n 10 $PY -u export_design.py $D $NS 3 --nojax --module=designs_hi > $OUT/export_more_$D.log 2>&1)
cmp -s <(head -6000 $NEW/starts_$D.txt) $OLD/starts_$D.txt || { echo "starts differ" > $OUT/FAILED_more; exit 1; }
cmp -s $NEW/design_$D.json $OLD/design_$D.json || { echo "design differs" > $OUT/FAILED_more; exit 1; }
cp $OLD/table_s18_p11.json $NEW/ 2>/dev/null
export SNS_DATA=$NEW
for w in 0 1 2 3; do
  c=$((16 + w))
  ( for ((k = 6000 + 100 * w; k < NS; k += 400)); do
      taskset -c $c nice -n 10 $J -t 1 --project=$ENV ../perf/ns_perf_driver.jl $D $k $((k + 100)) 3000 $OUT geo fast > $OUT/stdout_${D}_$k.txt 2>&1
    done ) &
  echo "cpu $c worker pid $! ($D, more)" >> $OUT/pids_more.txt
done
wait
echo done > $OUT/MORE_DONE
