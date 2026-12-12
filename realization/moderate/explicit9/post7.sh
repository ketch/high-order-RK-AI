#!/bin/bash
# post7.sh CORE TAG "LINES": zeros of rs7.jl in data/TAG.jsonl (order 23 with 60 stages): hp7.jl, build12.py, both tests. Detached, one core, 4 GB cap, at most 10,000 s. Stops after the first complete method
export core=$1 tag=$2 lines=$3 m1=../../../search/solutions/s19_p12_realization_smallcoef.txt OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 4000000
nohup setsid timeout 10000 taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; for l in $lines; do t=${tag}_$l; ok=0; for F in k10_B1q k10_B2q; do for w in 0 1; do [ $ok = 1 ] && continue; $JL hp7.jl data/$tag.jsonl $l data/$t.json data/$F.json $w > logs/$t.$F.hp$w.log 2>&1 && { ok=1; first=data/$F.json; wh=$w; }; done; done; [ $ok = 1 ] || continue
f=erk23_60_$t; python3 -B build12.py data/$t.json $first $m1 methods/$f.txt $wh > logs/$t.build.log 2>&1 || continue
python3 -B tools/series_test_own.py methods/$f.txt 60 23 > logs/series_$f.log 2>&1; python3 -B tools/forest_random.py methods/$f.txt 60 23 7 110 > logs/forest_$f.log 2>&1; break; done' > /dev/null 2>&1 < /dev/null &
echo "$! core $core post7 $tag $lines" | tee -a pids.txt
