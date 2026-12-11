#!/bin/bash
# (8,7) linear systems with one repeated node c_j = c_i (Lemma 5), modulo 65521; args: list of pairs "ij"
TL=${TL:-1800}
for ij in "$@"; do
  f=lin_p8_s7_R${ij}_65521
  [ -f ms/$f.out ] && continue
  python3 gen_ms.py 8 7 lin 65521 ms/$f.ms R$ij > ms/$f.gen 2>&1
  /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  echo "$f rc=$? $(date +%T) $(grep -h 'length of basis' ms/$f.out) $(tail -c 30 ms/$f.out | tr -d '\n') $(grep -h 'Maximum resident' ms/$f.log)" >> ms/batchR8.log
done
