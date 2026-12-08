#!/bin/bash
# post12.sh CORE TAG LINES STAGES FIRST.json METHOD1: for the lines of data/TAG.jsonl (sp12.jl): sp12hp.jl, build12.py, both tests; which last mark: 0, then 1. Detached, one core, 16 GB cap. Stops after the first complete method if STOP1=1
export core=$1 tag=$2 lines=$3 n=$4 first=$5 m1=$6 STOP1=${STOP1:-0} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 16000000
nohup setsid timeout 14000 taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; for l in $lines; do t=${tag}_$l; [ -e logs/$t.hp.log ] && continue
for F in $first; do for w in 0 1; do $JL sp12hp.jl data/$tag.jsonl $l data/$t.json $F $w > logs/$t.hp.log 2>&1 && break 2; done; done; [ -s data/$t.json ] || continue
p=$(python3 -c "import json; D=json.load(open(\"data/$t.json\")); print(D[\"K\"]+D[\"e\"]+3)"); f=erk${p}_${n}_$t; python3 -B build12.py data/$t.json $F $m1 methods/$f.txt $w > logs/$t.build.log 2>&1 || continue
python3 -B tools/series_test_own.py methods/$f.txt $n $p > logs/series_$f.log 2>&1; python3 -B tools/forest_random.py methods/$f.txt $n $p 7 110 > logs/forest_$f.log 2>&1; [ $STOP1 = 1 ] && break; done' > /dev/null 2>&1 < /dev/null &
echo "$! core $core post12 $tag $lines" | tee -a pids.txt
