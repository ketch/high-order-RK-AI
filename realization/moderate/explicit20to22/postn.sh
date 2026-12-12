#!/bin/bash
# postn.sh CORE K FILE.jsonl TAG FIRST LAST: lines FIRST..LAST of a solution file of n9.jl: n9hp.jl, build_n.py, both tests. One detached job, summary in logs/post_TAG.log.  PYTHON: interpreter with mpmath, gmpy2, numba, scipy
export core=$1 K=$2 F=$3 T=$4 l0=$5 l1=$6; [ -e logs/post_$T.log ] && { echo exists; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 NUMBA_NUM_THREADS=1 ; ulimit -v 16000000
export JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; : ${PYTHON:?}
nohup setsid taskset -c $core timeout 14000 bash -c '
case $K in 8) s=47; p=20;; 9) s=52; p=21;; 10) s=56; p=22;; esac
for l in $(seq $l0 $l1); do
  [ -z "$(sed -n ${l}p $F)" ] && continue; m=$(sed -n ${l}p $F | sed "s/.*\"mk\":\[\([0-9.]*\)[],].*/\1/"); first=-; mf=-; [ $K = 9 ] || mf=$(grep -lE "\"marks\": ?\[\"${m:0:9}" data/marks${K}_*.json data/k10_B?.json 2>/dev/null | head -n 1); [ $K = 10 ] && first=$mf:../../../search/solutions/s19_p12_realization_smallcoef.txt
  N=s${p}_${s}_${T}_$l; echo "line $l marks $mf"; [ -e methods/$N.txt ] && continue
  timeout 1200 $JL n9hp.jl $F $l data/$N.json $mf > logs/build_$N.log 2>&1 && timeout 1800 $PYTHON -u build_n.py data/$N.json $first methods/$N.txt >> logs/build_$N.log 2>&1
  if [ -e methods/$N.txt ]; then grep joined logs/build_$N.log; echo "BUILT $N"; timeout 1800 $PYTHON forest_random.py methods/$N.txt $s $p 1 110 > logs/forest_$N.log 2>&1; tail -n 1 logs/forest_$N.log; timeout 1800 $PYTHON series_test_own.py methods/$N.txt $s $p > logs/series_$N.log 2>&1; tail -n 2 logs/series_$N.log; else echo "FAILED $N: $(grep -E "Error|inconsistent|assert" logs/build_$N.log | tail -n 1 | cut -c1-200)"; fi
done; echo "JOB END"' > logs/post_$T.log 2>&1 < /dev/null &
echo "$! core $core postn $*" | tee -a pids.txt
