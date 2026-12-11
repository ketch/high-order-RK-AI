#!/bin/bash
# (7,6) linear systems with b = d(I-C) and c_j = c_i, modulo $PRIME; args: list of pairs "ij"; log ms/batchR_$PRIME.log
# each msolve in its own systemd scope (MemoryMax $MM), so a memory kill stops only that run
TL=${TL:-1800}; PR=${PRIME:-65521}; MM=${MM:-15G}
for ij in "$@"; do
  f=lin_p7_s6_b0_R${ij}_$PR
  [ -s ms/$f.out ] && continue
  python3 gen_ms.py 7 6 lin $PR ms/$f.ms bhat0,R$ij > ms/$f.gen 2>&1
  systemd-run --user --scope -q -p MemoryMax=$MM -p MemorySwapMax=0 /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  echo "$f rc=$? $(date +%T) $(grep -h 'length of basis' ms/$f.out) $(tail -c 30 ms/$f.out | tr -d '\n') $(grep -h 'Maximum resident' ms/$f.log)" >> ms/batchR_$PR.log
done
