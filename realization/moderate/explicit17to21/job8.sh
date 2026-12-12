#!/bin/bash
# job8.sh CORE K RANDOMSEED SECONDS: e8.jl, then for each solution (at most 12) e8hp.jl, build_ia.py and forest_random.py. One detached job. Summary: logs/job8_K_SEED.log
# PYTHON: interpreter with mpmath, gmpy2, numba, scipy. K = 7, 8 (marks from data/marksK_*.json), 10 (data/k10_B1.json, k10_B2.json)
core=$1; K=$2; sd=$3; sec=$4; T=${K}_$sd; [ -e logs/job8_$T.log ] && { echo exists; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 NUMBA_NUM_THREADS=1 K sd sec T; ulimit -v 16000000
export JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
nohup setsid taskset -c $core bash -c '
case $K in 7) s=40; p=18;; 8) s=44; p=19;; 10) s=53; p=21;; esac
$JL e8.jl $K $sd $sec data/e8j_$T.jsonl > logs/e8j_$T.log 2>&1; tail -n 1 logs/e8j_$T.log
n=$(cat data/e8j_$T.jsonl 2>/dev/null | wc -l); echo "solutions: $n"; [ $n -gt 12 ] && n=12
for l in $(seq 1 $n); do
  m=$(sed -n ${l}p data/e8j_$T.jsonl | sed "s/.*\"mk\":\[\([0-9.]*\),.*/\1/"); first=-; mf=$(grep -lE "\"marks\": ?\[\"${m:0:9}" data/marks${K}_*.json data/k10_B?.json 2>/dev/null | head -n 1); [ $K = 10 ] && first=$mf:../../../search/solutions/s19_p12_realization_smallcoef.txt
  N=s${p}_${s}_${sd}_$l; echo "line $l marks $mf"
  timeout 1200 $JL e8hp.jl data/e8j_$T.jsonl $l data/$N.json $mf > logs/build_$N.log 2>&1 && timeout 1800 $PYTHON -u build_ia.py data/$N.json $first methods/$N.txt >> logs/build_$N.log 2>&1
  if [ -e methods/$N.txt ]; then grep joined logs/build_$N.log; echo "BUILT $N"; timeout 900 $PYTHON forest_random.py methods/$N.txt $s $p > logs/forest_$N.log 2>&1; tail -n 1 logs/forest_$N.log; else echo "FAILED $N: $(grep -E "Error|inconsistent|assert" logs/build_$N.log | tail -n 1 | cut -c1-160)"; fi
done; echo "JOB END"' > logs/job8_$T.log 2>&1 < /dev/null &
echo "$! core $core job8 $*" | tee -a pids.txt
