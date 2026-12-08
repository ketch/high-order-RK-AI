#!/bin/bash
# pipe.sh TAG SEED : visible joint zeros -> real right ends -> tree equations -> tableaux -> series test (run through launch.sh, one core)
t=$1; s=$2; P="pools/pool1.txt pools/pool2.txt pools/pool3.txt"
julia tmp/v1.jl $s 240 tmp/${t}_v.txt tmp/x2a.txt,tmp/x2c.txt tmp/y1a.txt 2>&1 | tail -n 12
[ -s tmp/${t}_v.txt ] || { echo "no visible joint zeros"; exit 1; }
julia tmp/w3.jl $s 420 tmp/${t}_w.txt tmp/${t}_v.txt $P 2>&1 | tail -n 24
cat tmp/${t}_w.txt tmp/j7a.txt > tmp/${t}_j.txt
MAXSOL=3 julia tmp/m3.jl $s 2400 tmp/${t}_s.txt tmp/${t}_j.txt 2>&1 | tail -n 16
n=$(wc -l < tmp/${t}_s.txt); echo "solutions $n"
for i in $(seq 1 $n); do julia build32T.jl tmp/${t}_s.txt $i built/${t}_$i.txt 520 && python3 tmp/series_test_own.py built/${t}_$i.txt 32 18; done
