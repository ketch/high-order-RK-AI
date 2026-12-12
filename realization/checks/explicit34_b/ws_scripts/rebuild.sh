#!/bin/bash
# rebuild.sh LINE SEEDFILE TAG: author pipeline (hpr.jl + build12d.py, as in postX.sh) in the scratch copy; outputs rb/TAG_*.
l=$1; seed=$2; tag=$3; cd ~/rk_chk34b/w; mkdir -p rb
export RED=redup ESEL=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
[ -s rb/${tag}.json ] || $JL hpr.jl data/B34a.zeros.jsonl $l rb/${tag}.json data/k17T1.json 0 > rb/${tag}.hp0.log 2>&1 || exit 1
python3 -B build12d.py rb/${tag}.json data/k17T1.json $seed rb/${tag}_erk.txt 0 > rb/${tag}.buildd.log 2>&1 || exit 2
echo DONE
