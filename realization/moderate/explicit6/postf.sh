#!/bin/bash
# postf.sh CORE IN.jsonl LINE OUT METHOD WHICH: high precision (fp6hp.jl) and tree test (fbuild.py) of a first part: data/OUT.json, logs/OUT.{hp,tree}.log. Detached, one core, 16 GB cap
export core=$1 in=$2 line=$3 out=$4 m=$5 w=$6 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 16000000
[ -e logs/$out.hp.log ] && { echo "logs/$out.hp.log exists"; exit 1; }
nohup setsid timeout 14000 taskset -c $core bash -c '$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns fp6hp.jl $in $line data/$out.json > logs/$out.hp.log 2>&1 && python3 -B fbuild.py data/$out.json $m $w > logs/$out.tree.log 2>&1' > /dev/null 2>&1 < /dev/null &
echo "$! core $core postf $out" | tee -a pids.txt
