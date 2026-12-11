#!/bin/bash
# postR.sh NAME LINE FIRST.json SEEDFILE STAGES ORDER: as post32.sh, for other first parts
name=$1; l=$2; first=$3; m1=$4; n=$5; p=$6; t=${name}_$l
JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; export RED=redup
[ -s data/$t.json ] || { for w in 0 1; do $JL hpr.jl data/$name.zeros.jsonl $l data/$t.json $first $w > logs/$t.hp$w.log 2>&1 && break; done; }
[ -s data/$t.json ] || exit 1
f=erk${p}_${n}_${t}d; python3 -B build12d.py data/$t.json $first $m1 tmp/$f.txt 0 > logs/$t.buildd.log 2>&1 || exit 1
python3 -B tools/series_test_own.py tmp/$f.txt $n $((p+1)) > logs/series_$f.log 2>&1
python3 -B tools/forest_random.py tmp/$f.txt $n $((p+1)) 4711 140 > logs/forest_$f.log 2>&1
