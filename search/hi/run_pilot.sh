#!/bin/bash
# Pilot of geodesic NS (reverse kernel, maxiters 3000) on the two buildable order-11 designs:
# 8 CPUs per design (allocation 32-43, 50-53), 25 starts per CPU (starts 0-199 per design).
ulimit -v 16000000
cd ~/rk_search/search/structured_ns
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
OUT=~/rk_search/p11/pilot; mkdir -p $OUT
D1=lob17_p11_o12333_q4_seq3451122345_u012
D2=lob18_p11_o123334_q4445555555_seq3451122345_u012
CPUS=(32 33 34 35 36 37 38 39 40 41 42 43 50 51 52 53)
for w in 0 1 2 3 4 5 6 7; do
  taskset -c ${CPUS[$w]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $D1 $((25*w)) $((25*w+25)) 3000 $OUT geo rev > $OUT/stdout_d1_$w.txt 2>&1 &
  taskset -c ${CPUS[$((w+8))]} nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl $D2 $((25*w)) $((25*w+25)) 3000 $OUT geo rev > $OUT/stdout_d2_$w.txt 2>&1 &
done
wait
echo done > $OUT/ALL_DONE
