#!/bin/bash
# Rerun (starts 0-199, chunks of 50) of the three 19-20-stage designs whose run_small.sh drivers stopped at
# the reference check (best agreement 1.4e-12 to 3.8e-12; tolerance now 1e-10), on CPUs 8-13, 46, 47,
# with the driver that logs singular iterates instead of stopping. Exports in data/ (run_small.sh) are reused.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
OUT=~/rk_search/p11/small2; mkdir -p $OUT
echo "launcher pid $$ (process group $(ps -o pgid= $$))" > $OUT/pids.txt
cd ~/rk_search/search/structured_ns
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
CHUNKS=()
for d in lob20_p11_o12333444_q5_seq3451122345_u012 rad19_p11_o123334444_q5_seq34512345_u012 rad20_p11_o123334444_q5_seq345112345_u012; do
  for k in 0 50 100 150; do CHUNKS+=("$d $k"); done
done
CPUS=(8 9 10 11 12 13 46 47)
for w in 0 1 2 3 4 5 6 7; do
  mine=(); for ((i = w; i < ${#CHUNKS[@]}; i += 8)); do mine+=("${CHUNKS[$i]}"); done
  ( for ch in "${mine[@]}"; do set -- $ch
      taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $1 $2 $(($2 + 50)) 3000 $OUT geo rev > $OUT/stdout_$1_$2.txt 2>&1
    done ) &
  echo "cpu ${CPUS[$w]} worker pid $! chunks: ${mine[*]}" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
