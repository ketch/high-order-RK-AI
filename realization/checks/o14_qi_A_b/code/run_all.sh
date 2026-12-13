#!/bin/sh
# one (prime, state) per run; each run is short (under a minute on one core)
cd "$(dirname "$0")"
for q in 19 23 29 31 37 41 43 47 53 59 61 67 71 73 79 83 89 97 101 103 107; do
  for st in Ia Ib IIa IIb; do
    timeout 80 python3 controls.py $q $st > ../logs/controls_${q}_${st}.txt 2>&1 || echo "run $q $st: exit $?" >> ../logs/controls_failures.txt
  done
done
echo done > ../logs/controls_done.txt
