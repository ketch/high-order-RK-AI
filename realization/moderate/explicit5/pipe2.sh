#!/bin/bash
# pipe2.sh CORE TAG SP q e K ords nW MARKS SEED SECONDS FIRST.json METHOD1 METHOD2 STAGES: one detached job on one core: search with SP.jl (sp5, sp7) until one solution is found,
# high precision (SPhp.jl), tableau (build4.py), both tests. Environment variables (TOP, PAT, IT, DMAX, L1) are passed on. FIRST.json has the marks of the first lines of MARKS in their order (which = 0, 1, ..).
# Logs: logs/TAG.{search,hp,build,series,forest}.log
export core=$1 tag=$2 sp=$3 q=$4 e=$5 K=$6 ords=$7 nW=$8 mk=$9 sd=${10} lim=${11} first=${12} m1=${13} m2=${14} n=${15}; export p=$((K+e+3)) STOPN=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 16000000
[ -e logs/$tag.search.log ] && { echo "logs/$tag.search.log exists"; exit 1; }
nohup setsid taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; $JL $sp.jl $q $e $K $ords $nW $mk 100000000 $sd data/$tag.jsonl $lim > logs/$tag.search.log 2>&1; [ -s data/$tag.jsonl ] || exit
for w in 0 1; do $JL ${sp}hp.jl data/$tag.jsonl 1 data/$tag.json $first $w > logs/$tag.hp$w.log 2>&1 && break; done; [ -s data/$tag.json ] || exit
python3 -B build4.py data/$tag.json $first $m1 $m2 methods/erk${p}_${n}_$tag.txt $w > logs/$tag.build.log 2>&1 && python3 -B tools/series_test_own.py methods/erk${p}_${n}_$tag.txt $n $p > logs/series_erk${p}_${n}_$tag.log 2>&1; python3 -B tools/forest_random.py methods/erk${p}_${n}_$tag.txt $n $p > logs/forest_erk${p}_${n}_$tag.log 2>&1' > /dev/null 2>&1 < /dev/null &
echo "$! core $core pipe $tag" | tee -a pids.txt
