#!/bin/bash
# piped.sh CORE TAG WORD OPENINGS K MARKS SEED STAGES FIRST.json METHOD1 SECONDS: rsq.jl until one zero is found, then hpl.jl, build12.py and both tests; if a step fails, again with the next random seed. Stops after the first complete method or after SECONDS.
# Environment as for rsq.jl (TRY, STEP, GR, FORM, TRI, RR). Detached, one core, 3 GB cap, PID recorded. Logs: logs/TAG_k.{search,hp0,hp1,build}.log, logs/{series,forest}_erk*_TAG_k.log
export core=$1 tag=$2 wd=$3 ops=$4 K=$5 mk=$6 sd=$7 n=$8 first=$9 m1=${10} lim=${11} NZ=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 3000000
[ -e logs/${tag}_1.search.log ] && { echo "$tag exists"; exit 1; }
nohup setsid timeout $((lim+3000)) taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; e=$((10+${#wd})); p=$((K+e+3)); T0=$SECONDS; k=0
while [ $((SECONDS-T0)) -lt $lim ]; do k=$((k+1)); t=${tag}_$k; $JL rsq.jl $wd $ops $K $mk $((sd+1000*(k-1))) data/$t.jsonl $((lim-SECONDS+T0)) > logs/$t.search.log 2>&1; [ -s data/$t.jsonl ] || break
for w in 0 1; do $JL hpl.jl data/$t.jsonl 1 data/$t.json $first $w > logs/$t.hp$w.log 2>&1 && break; done; [ -s data/$t.json ] || continue
f=erk${p}_${n}_$t; python3 -B build12.py data/$t.json $first $m1 methods/$f.txt $w > logs/$t.build.log 2>&1 || continue
python3 -B tools/series_test_own.py methods/$f.txt $n $p > logs/series_$f.log 2>&1; python3 -B tools/forest_random.py methods/$f.txt $n $p 7 110 > logs/forest_$f.log 2>&1; break; done' > /dev/null 2>&1 < /dev/null &
echo "$! core $core piped $tag" | tee -a pids.txt
