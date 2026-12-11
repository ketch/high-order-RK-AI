#!/bin/bash
# Branch END-only of (7,6) (NOTES 3.9): b = d(I-C), c_6 = 1, rho_0 = 0, and one repeated node; modulo $PRIME.
TL=${TL:-1800}; PR=${PRIME:-65521}; MM=${MM:-15G}
for ij in "$@"; do
  i=${ij:0:1}; j=${ij:1:1}
  if [ "$j" = "6" ]; then extra="bhat0,rho0,c6=1,c$i=1"; else extra="bhat0,rho0,c6=1,R$ij"; fi
  f=lin_p7_s6_FT_R${ij}_$PR
  [ -s ms/$f.out ] && continue
  python3 gen_ms.py 7 6 lin $PR ms/$f.ms $extra > ms/$f.gen 2>&1
  systemd-run --user --scope -q -p MemoryMax=$MM -p MemorySwapMax=0 /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  echo "$f rc=$? $(date +%T) $(grep -h 'length of basis' ms/$f.out) $(tail -c 30 ms/$f.out | tr -d '\n') $(grep -h 'Maximum resident' ms/$f.log)" >> ms/batchFT_$PR.log
done
