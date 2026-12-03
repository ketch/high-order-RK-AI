#!/bin/bash
# Follow-up (manager-approved): more starts on rad20 (the 20-stage success; starts 200-999), lob19 (starts
# 200-999) and the new rad19 single-2 variant (export, then starts 0-999), in chunks of 100 starts.
# 24 CPUs: 8-13, 46, 47 (after their run_small.sh jobs) and 32-43, 50-53 (after their batch2 workers).
# Each CPU waits until no ns_structured_driver/export job of mine runs on it. Output ~/rk_search/p11/follow/.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
ulimit -v 16000000
OUT=~/rk_search/p11/follow; mkdir -p $OUT
echo "launcher pid $$ (process group $(ps -o pgid= $$))" > $OUT/pids.txt
cd ~/rk_search/search/structured_ns
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
R20=rad20_p11_o12333444_q5_seq3451122345_u012
L19=lob19_p11_o1233344_q5_seq3451122345_u012
R19=rad19_p11_o12333444_q5_seq345112345_u012
CPUS=(8 9 10 11 12 13 46 47 32 33 34 35 36 37 38 39 40 41 42 43 50 51 52 53)
CHUNKS=()
for k in 200 300 400 500 600 700 800 900; do CHUNKS+=("$R20 $k"); CHUNKS+=("$L19 $k"); done
for k in 0 100 200 300 400 500 600 700 800 900; do CHUNKS+=("$R19 $k"); done
busy() {   # is any of my search jobs running on CPU $1?
  ps -u ketch -o psr=,args= | awk -v c=$1 '$1==c' | grep -q -E "[n]s_structured_driver|[e]xport_design"
}
worker() {
  local c=$1; shift
  while busy $c; do sleep 30; done
  if [ $c -eq 13 ]; then
    taskset -c 13 nice -n 10 ../../venv/bin/python -u export_design.py $R19 1000 3 --nojax --module=designs_hi > $OUT/export_$R19.log 2>&1 \
    && cp data/design_$R19.json data/starts_$R19.txt data/ref_$R19.json $OUT/ && touch $OUT/R19_EXPORTED
  fi
  for ch in "$@"; do
    set -- $ch; d=$1; k0=$2
    if [ $d = $R19 ]; then while [ ! -f $OUT/R19_EXPORTED ]; do sleep 20; done; fi
    taskset -c $c nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $d $k0 $((k0 + 100)) 3000 $OUT geo rev > $OUT/stdout_${d}_$k0.txt 2>&1
  done
}
# the rad19 export runs first, on CPU 13, inside that CPU's worker (see worker)
n=${#CPUS[@]}
for w in $(seq 0 $((n - 1))); do
  mine=(); for ((i = w; i < ${#CHUNKS[@]}; i += n)); do mine+=("${CHUNKS[$i]}"); done
  [ ${#mine[@]} -eq 0 ] && continue
  worker ${CPUS[$w]} "${mine[@]}" &
  echo "cpu ${CPUS[$w]} worker pid $! chunks: ${mine[*]}" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
