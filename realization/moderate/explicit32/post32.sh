#!/bin/bash
# post32.sh NAME LINE: high precision (hpr.jl, RED=redup), tableau with 110 digits (build12d.py), tests (series, forest seed 4711 with 140 digits, through ORDER+1)
name=$1; l=$2; t=${name}_$l; first=data/k15_S1.json; m1=data/s36_p17_first.txt; n=118; p=32  # data/s36_p17_first.txt removed 2026-12-12; see realization/cleanup/METHODS.md
JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; export RED=redup
[ -s data/$t.json ] || { for w in 0 1; do $JL hpr.jl data/$name.zeros.jsonl $l data/$t.json $first $w > logs/$t.hp$w.log 2>&1 && break; done; }
w=$(grep -l . logs/$t.hp1.log 2>/dev/null | wc -l); [ -s data/$t.json ] || exit 1
f=erk${p}_${n}_${t}d; python3 -B build12d.py data/$t.json $first $m1 tmp/$f.txt 0 > logs/$t.buildd.log 2>&1 || exit 1
python3 -B tools/series_test_own.py tmp/$f.txt $n $((p+1)) > logs/series_$f.log 2>&1
python3 -B tools/forest_random.py tmp/$f.txt $n $((p+1)) 4711 140 > logs/forest_$f.log 2>&1
