#!/bin/bash
# Manager, 2026-12-03 night (user approved): 18-stage order-11 run, six designs derived from the 19-stage
# successes (designs_hi.py section (f)), starts 0-14999 each, 40 workers on CPUs 8-39, 48-55.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=~/rk_search/p11/o18; mkdir -p $OUT
echo "launcher pid $$ (process group $(ps -o pgid= $$))" > $OUT/pids.txt
cd ~/rk_search/search/structured_ns_o18
DES=(lob18_p11_o123334_q5_seq3451122345_u012 lob18_p11_o1233344_q5_seq345112345_u012 lob18_p11_o1233344_q5_seq345122345_u012
     rad18_p11_o1233344_q5_seq345112345_u012 rad18_p11_o12333444_q5_seq34512345_u012 rad18_p11_o123334_q5_seq3451122345_u012)
for d in "${DES[@]}"; do n=$(wc -l < data/starts_$d.txt); [ "$n" = "15000" ] || { echo "missing starts for $d ($n)" > $OUT/FAILED; exit 1; }; done
CH=(); for ((k = 0; k < 15000; k += 100)); do for d in "${DES[@]}"; do CH+=("$d $k"); done; done
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
CPUS=($(seq 8 39) $(seq 48 55))
for w in $(seq 0 39); do
  ( for ((i = w; i < ${#CH[@]}; i += 40)); do set -- ${CH[$i]}
      taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $1 $2 $(($2 + 100)) 3000 $OUT geo rev > $OUT/stdout_$1_$2.txt 2>&1
    done ) &
  echo "cpu ${CPUS[$w]} worker pid $!" >> $OUT/pids.txt
done
wait
echo done > $OUT/ALL_DONE
