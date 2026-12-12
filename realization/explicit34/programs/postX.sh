#!/bin/bash
# postX.sh NAME LINE FIRST.json SEEDFILE STAGES ORDER HP.jl RED [ESEL]: postR.sh (rk_explicit33) with the high-precision program and the
# equations as arguments (hpr.jl + redup/redue, hpo.jl + redo/redoe); tests through ORDER+1 (forest 140 digits seed 4711; series 160 digits)
name=$1; l=$2; first=$3; m1=$4; n=$5; p=$6; hp=$7; export RED=$8 ESEL=${9:-1}; t=${name}_$l
JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
[ -s data/$t.json ] || { for w in 0 1; do $JL $hp data/$name.zeros.jsonl $l data/$t.json $first $w > logs/$t.hp$w.log 2>&1 && break; done; }
[ -s data/$t.json ] || exit 1
f=erk${p}_${n}_${t}d; python3 -B build12d.py data/$t.json $first $m1 tmp/$f.txt 0 > logs/$t.buildd.log 2>&1 || exit 1
DPS=160 python3 -B tools/series_test_dps.py tmp/$f.txt $n $((p+1)) > logs/series_$f.log 2>&1
python3 -B tools/forest_random.py tmp/$f.txt $n $((p+1)) 4711 140 > logs/forest_$f.log 2>&1
