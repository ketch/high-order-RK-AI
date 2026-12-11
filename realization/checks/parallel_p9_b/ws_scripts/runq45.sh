#!/bin/bash
# queue on core 45 after the depth-10 search: polish controls, then msolve controls
cd ~/rk_chk_p9_b; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while kill -0 1541686 2>/dev/null; do sleep 20; done
for k in 0 12; do
  (ulimit -v 16000000; taskset -c 45 ~/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns polish_full.jl 9 9 out_d10/p9_L9_s2_k$k.txt 256 15 > polish_d10_k$k.log 2>&1)
done
MS=$HOME/rk_msolve/inst/bin/msolve
for f in note_p6_w11111_P65521 full_p6_w11111 note_p7_w111111_P65521 full_p7_w111111 full_p4_w211 full_p5_w11111; do
  t0=$(date +%s.%N)
  systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 timeout 1200 taskset -c 45 /usr/bin/time -v $MS -t 1 -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  rc=$?; t1=$(date +%s.%N)
  echo "$f rc=$rc time=$(echo "$t1 - $t0" | bc) maxrss_kB=$(grep "Maximum resident" ms/$f.log | awk "{print \$6}") out: $(grep -v "^#" ms/$f.out 2>/dev/null | tr -d "\n" | cut -c1-120)" >> ms_results.txt
done
