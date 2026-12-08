#!/bin/bash
# all43.sh IN TAG MAX : tableaux from the joint zeros IN (build43b.jl: without and with the tree equation) and the two all-trees tests
n=$(wc -l < $1); [ $n -gt $3 ] && n=$3
for i in $(seq 1 $n); do
  o=built/$2_$i; [ -e $o.lin ] && continue; echo "== $2 $i"; timeout 900 julia build43b.jl $1 $i $o 520 $i || continue
  python3 tmp/forest_random.py $o.lin 43 21 1 130
  for k in 1 2 3; do [ -e $o.$k ] && echo "-- $o.$k" && python3 tmp/forest_random.py $o.$k 43 21 1 130 && python3 tmp/series_test_own.py $o.$k 43 21; done
done
