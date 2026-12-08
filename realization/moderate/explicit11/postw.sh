#!/bin/bash
# postw.sh CORE NAME "LINES" STAGES FIRST.json METHOD1: zeros of redw.jl in data/NAME.zeros.jsonl: high precision (hpr.jl of ../explicit10 with RED=redw), tableau (build12.py), both tests; stops after the first complete method. One core, 3 GB cap, PID recorded.
export core=$1 name=$2 lines=$3 n=$4 first=$5 m1=$6 RED=${RED:-redw} RR=${RR:-1.2} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 3000000
nohup setsid timeout 3000 taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; z=data/$name.zeros.jsonl
for l in $lines; do t=${name}_$l; for w in 0 1; do $JL hpr.jl $z $l data/$t.json $first $w > logs/$t.hp$w.log 2>&1 && break; done; [ -s data/$t.json ] || continue
p=$(python3 -c "import json; D=json.load(open(\"data/$t.json\")); print(D[\"K\"]+D[\"e\"]+3)"); f=erk${p}_${n}_$t; python3 -B build12.py data/$t.json $first $m1 methods/$f.txt $w > logs/$t.build.log 2>&1 || continue
python3 -B tools/series_test_own.py methods/$f.txt $n $p > logs/series_$f.log 2>&1; python3 -B tools/forest_random.py methods/$f.txt $n $p 7 110 > logs/forest_$f.log 2>&1; break; done' > logs/${name}_post_$core.log 2>&1 < /dev/null &
echo "$! core $core postw $name $lines" | tee -a pids.txt
