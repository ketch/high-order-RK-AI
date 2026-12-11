#!/bin/bash
# generate and solve (7,6) linear systems with b = d(I-C) and one repeated node c_j = c_i, modulo 65521
TL=${TL:-900}
for i in 1 2 3 4 5; do for j in $(seq $((i+1)) 6); do
  f=lin_p7_s6_b0_R$i${j}_65521
  python3 gen_ms.py 7 6 lin 65521 ms/$f.ms bhat0,R$i$j > ms/$f.gen 2>&1
  /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  echo "$f rc=$? $(date +%T) $(grep -h 'length of basis' ms/$f.out) $(tail -c 30 ms/$f.out | tr -d '\n')" >> ms/batchR.log
done; done
