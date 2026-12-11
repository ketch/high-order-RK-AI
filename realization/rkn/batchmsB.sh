#!/bin/bash
# branches FF and TF of (7,6) with the repeated node c_i = c_6 (NOTES 3.9); modulo $PRIME
TL=${TL:-1800}; PR=${PRIME:-65521}; MM=${MM:-15G}
for br in FF TF; do for i in 1 2 3 4 5; do
  if [ $br = TF ]; then extra="bhat0,c1=0,R${i}6,TF,ROWS"; else extra="bhat0,R${i}6,FF,ROWS"; fi
  f=lin_p7_s6_${br}r_R${i}6_$PR
  [ -s ms/$f.out ] && continue
  python3 gen_ms.py 7 6 lin $PR ms/$f.ms $extra > ms/$f.gen 2>&1
  systemd-run --user --scope -q -p MemoryMax=$MM -p MemorySwapMax=0 /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  echo "$f rc=$? $(date +%T) $(grep -h 'length of basis' ms/$f.out) $(tail -c 30 ms/$f.out | tr -d '\n') $(grep -h 'Maximum resident' ms/$f.log)" >> ms/batchB_$PR.log
done; done
