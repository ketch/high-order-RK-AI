#!/bin/bash
# pipe4.sh TAG SEED ROUNDS : rounds of m4.jl (tree equations, 1200 s) from all joint zeros found so far by pipe2 and pipe3; then tableaux and series test (run through launch.sh, one core)
t=$1; s=$2; touch tmp/${t}_s.txt
for r in $(seq 1 $3); do
  cat tmp/j7a.txt tmp/p2_j.txt tmp/p3_j.txt 2>/dev/null | sort -u > tmp/${t}_in_$r.txt; echo "== round $r, joint zeros $(wc -l < tmp/${t}_in_$r.txt)"
  MAXSOL=2 julia tmp/m4.jl $((s+r)) 1200 tmp/${t}_s.txt tmp/${t}_in_$r.txt 2>&1 | tail -n 5 | cut -c1-500
  [ -s tmp/${t}_s.txt ] && break
done
n=$(wc -l < tmp/${t}_s.txt); echo "solutions $n"
for i in $(seq 1 $n); do julia build32T.jl tmp/${t}_s.txt $i built/${t}_$i.txt 520 && python3 tmp/series_test_own.py built/${t}_$i.txt 32 18; done
