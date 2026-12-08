#!/bin/bash
# post2.sh CORE TAG SP LINE q e K FIRST.json WHICH METHOD1 METHOD2 STAGES: the steps of pipe2.sh after the search, for line LINE of data/TAG.jsonl. Detached, one core, 16 GB cap.
export core=$1 tag=$2 sp=$3 line=$4 q=$5 e=$6 K=$7 first=$8 w=$9 m1=${10} m2=${11} n=${12}; export p=$((K+e+3)) t=${tag}_$line OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 16000000
[ -e logs/$t.hp.log ] && { echo "logs/$t.hp.log exists"; exit 1; }
nohup setsid timeout 14000 taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; f=erk${p}_${n}_$t
$JL ${sp}hp.jl data/$tag.jsonl $line data/$t.json $first $w > logs/$t.hp.log 2>&1 && python3 -B build4.py data/$t.json $first $m1 $m2 methods/$f.txt $w > logs/$t.build.log 2>&1 && python3 -B tools/series_test_own.py methods/$f.txt $n $p > logs/series_$f.log 2>&1 && python3 -B tools/forest_random.py methods/$f.txt $n $p 1 110 > logs/forest_$f.log 2>&1' > /dev/null 2>&1 < /dev/null &
echo "$! core $core post $t" | tee -a pids.txt
