#!/bin/bash
# hpall.sh CORE FILE.jsonl TAG FIRST LAST: j8hp.jl for the lines FIRST..LAST of FILE: data/TAG_LINE.json (second part), data/TAG_LINE.first.json (first part)
export core=$1 F=$2 T=$3 l0=$4 l1=$5; [ -e logs/hp_${T}_$l0.log ] && { echo exists; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 MODE=0; ulimit -v 16000000
export JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
nohup setsid taskset -c $core timeout 6000 bash -c 'for l in $(seq $l0 $l1); do timeout 900 $JL j8hp.jl $F $l data/${T}_$l > logs/hp1_${T}_$l.log 2>&1 && echo "OK $l" || echo "FAILED $l"; done; echo END' > logs/hp_${T}_$l0.log 2>&1 < /dev/null &
echo "$! core $core hpall $*" | tee -a pids.txt
