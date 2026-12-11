#!/bin/bash
# like batchmsR.sh, for an explicit list of pairs (e.g. "56 46 36"), results appended to ms/batchR.log
TL=${TL:-900}
for ij in "$@"; do
  f=lin_p7_s6_b0_R${ij}_65521
  [ -f ms/$f.out ] && continue
  python3 gen_ms.py 7 6 lin 65521 ms/$f.ms bhat0,R$ij > ms/$f.gen 2>&1
  /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  echo "$f rc=$? $(date +%T) $(grep -h 'length of basis' ms/$f.out) $(tail -c 30 ms/$f.out | tr -d '\n')" >> ms/batchR.log
done
