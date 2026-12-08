#!/bin/bash
# pipe3.sh TAG SEED ROUNDS : as pipe2.sh, but every round first makes new zeros of the linear part, new walks and new left ends (about 35 minutes a round, one core, through launch.sh)
t=$1; s=$2; P="pools/pool1.txt pools/pool2.txt pools/pool3.txt"; touch tmp/${t}_{x1,x2,w2,wk,y1,j,s}.txt; cat tmp/j7a.txt >> tmp/${t}_j.txt
for r in $(seq 1 $3); do
  k=$((s+r)); echo "== round $r"
  julia tmp/x1.jl $k 200 tmp/${t}_x1_$r.txt 2>&1 | tail -n 1 | cut -c1-200
  julia tmp/x2.jl $k 150 tmp/${t}_x2.txt tmp/${t}_x1_$r.txt 2>&1 | tail -n 1 | cut -c1-200
  julia tmp/w2.jl $k 350 tmp/${t}_w2.txt tmp/${t}_x2.txt $P 2>&1 | tail -n 1 | cut -c1-300
  julia tmp/m2.jl $k 250 tmp/${t}_m2_$r.txt tmp/${t}_w2.txt tmp/w2b.txt 2>&1 | tail -n 1 | cut -c1-300
  awk 'NR%6==0' tmp/${t}_m2_$r.txt.walk >> tmp/${t}_wk.txt
  julia tmp/y1.jl $k 200 tmp/${t}_y1.txt 2>&1 | tail -n 1 | cut -c1-200
  julia tmp/j7s.jl $k 400 tmp/${t}_j.txt tmp/${t}_wk.txt,tmp/${t}_w2.txt tmp/${t}_y1.txt tmp/y1a.txt 2>&1 | tail -n 3 | cut -c1-400
  MAXSOL=2 julia tmp/m3.jl $k 500 tmp/${t}_s.txt tmp/${t}_j.txt 2>&1 | tail -n 4 | cut -c1-500
  [ -s tmp/${t}_s.txt ] && break
done
n=$(wc -l < tmp/${t}_s.txt); echo "solutions $n"
for i in $(seq 1 $n); do julia build32T.jl tmp/${t}_s.txt $i built/${t}_$i.txt 520 && python3 tmp/series_test_own.py built/${t}_$i.txt 32 18; done
