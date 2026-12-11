#!/bin/bash
# sequential msolve runs: args = list of basenames in ms/ (without .ms); each with a time limit of $TL seconds
TL=${TL:-7200}
for f in "$@"; do
  /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  echo "$f rc=$? $(date +%T)" >> ms/batch.log
done
