#!/bin/bash
# after_first.sh JSONL LINE TAG SEEDFILE: high precision for a first-part zero of fpt.jl, then marks file (runs in the foreground of a detached job)
f=$1; l=$2; t=$3; m1=$4
JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
$JL fp6hp.jl $f $l data/$t.json > logs/$t.hp.log 2>&1 || { echo "hp failed"; exit 1; }
python3 -B mkmarks.py data/marks_$t.txt data/$t.json:0 && cat data/marks_$t.txt
