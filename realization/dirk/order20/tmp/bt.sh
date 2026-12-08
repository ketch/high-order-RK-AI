#!/bin/bash
# bt.sh IN TAG BUILD STAGES ORDER MAX : builds a tableau for every line of IN and runs the two all-trees tests
n=$(wc -l < $1); [ $n -gt $6 ] && n=$6
for i in $(seq 1 $n); do [ -e built/$2_$i.txt ] && continue; echo "== $2 $i"; julia $3 $1 $i built/$2_$i.txt 520 && python3 tmp/forest_random.py built/$2_$i.txt $4 $5 && python3 tmp/series_test_own.py built/$2_$i.txt $4 $5; done
