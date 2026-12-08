#!/bin/bash
# pipe2.sh TAG SEED ROUNDS : rounds of (join linear zeros and left ends, 400 s; tree equations from all joined points, 500 s); then tableaux and series test for every solution (run through launch.sh, one core)
t=$1; s=$2; touch tmp/${t}_j.txt tmp/${t}_s.txt; cat tmp/j7a.txt >> tmp/${t}_j.txt
for r in $(seq 1 $3); do
  julia tmp/j7s.jl $((s+r)) 400 tmp/${t}_j.txt tmp/wk3.txt,tmp/w2a_12.txt,tmp/w2b.txt,tmp/sol4.txt tmp/y1a.txt 2>&1 | tail -n 6 | cut -c1-400
  MAXSOL=2 julia tmp/m3.jl $((s+r)) 500 tmp/${t}_s.txt tmp/${t}_j.txt 2>&1 | tail -n 6 | cut -c1-500
  [ -s tmp/${t}_s.txt ] && break
done
n=$(wc -l < tmp/${t}_s.txt); echo "solutions $n"
for i in $(seq 1 $n); do julia build32T.jl tmp/${t}_s.txt $i built/${t}_$i.txt 520 && python3 tmp/series_test_own.py built/${t}_$i.txt 32 18; done
