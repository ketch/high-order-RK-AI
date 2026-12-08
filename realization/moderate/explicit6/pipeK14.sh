#!/bin/bash
# pipeK14.sh CORE TAG e q ords nW SEED SECONDS FIRST.json WHICH METHOD1 METHOD2 STAGES: loose second part (sp.jl of ../explicit4) for one first part, then high precision, tableau, both tests. Detached, one core, 16 GB cap.
export core=$1 tag=$2 e=$3 q=$4 ords=$5 nW=$6 sd=$7 lim=$8 first=$9 w=${10} m1=${11} m2=${12} n=${13} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 STOPN=3; ulimit -v 16000000
[ -e logs/$tag.search.log ] && { echo "logs/$tag.search.log exists"; exit 1; }
nohup setsid taskset -c $core bash -c 'JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; K=$(python3 -c "import json; print(json.load(open(\"$first\"))[\"K\"])"); p=$((K+e+3)); python3 mkmarks.py data/marks_$tag.txt $first:$w || exit; f=erk${p}_${n}_$tag
$JL sp.jl $q $e $K $ords $nW data/marks_$tag.txt 100000000 $sd data/$tag.jsonl $lim > logs/$tag.search.log 2>&1; [ -s data/$tag.jsonl ] || exit
for l in 1 2 3; do $JL sphp.jl data/$tag.jsonl $l data/$tag.json $first $w > logs/$tag.hp$l.log 2>&1 && python3 -B build4.py data/$tag.json $first $m1 $m2 methods/$f.txt $w > logs/$tag.build$l.log 2>&1 && break; done; [ -s methods/$f.txt ] || exit
python3 -B tools/series_test_own.py methods/$f.txt $n $p > logs/series_$f.log 2>&1; python3 -B tools/forest_random.py methods/$f.txt $n $p 7 110 > logs/forest_$f.log 2>&1' > /dev/null 2>&1 < /dev/null &
echo "$! core $core pipeK14 $tag" | tee -a pids.txt
