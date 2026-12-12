#!/bin/bash
# post8.sh CORE K FILE.jsonl TAG FIRST LAST: for the lines FIRST..LAST of a solution file of e8.jl or e8r.jl: e8hp.jl, build_ia.py, forest_random.py. One detached job, summary in logs/post_TAG.log
# PYTHON: interpreter with mpmath, gmpy2, numba, scipy. Existing methods are not built again.
export core=$1 K=$2 F=$3 T=$4 l0=$5 l1=$6; [ -e logs/post_$T.log ] && { echo exists; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 NUMBA_NUM_THREADS=1; ulimit -v 16000000
export JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
nohup setsid taskset -c $core bash -c '
case $K in 7) s=40; p=18;; 8) s=44; p=19;; 10) s=53; p=21;; esac
for l in $(seq $l0 $l1); do
  m=$(sed -n ${l}p $F | sed "s/.*\"mk\":\[\([0-9.]*\),.*/\1/"); [ -z "$m" ] && continue; first=-; mf=$(grep -lE "\"marks\": ?\[\"${m:0:9}" data/marks${K}_*.json data/k10_B?.json 2>/dev/null | head -n 1); [ $K = 10 ] && first=$mf:../../../search/solutions/s19_p12_realization_smallcoef.txt
  N=s${p}_${s}_${T}_$l; echo "line $l marks $mf"; [ -e methods/$N.txt ] && continue
  timeout 1200 $JL e8hp.jl $F $l data/$N.json $mf > logs/build_$N.log 2>&1 && timeout 1800 $PYTHON -u build_ia.py data/$N.json $first methods/$N.txt >> logs/build_$N.log 2>&1
  if [ -e methods/$N.txt ]; then grep joined logs/build_$N.log; echo "BUILT $N"; timeout 900 $PYTHON forest_random.py methods/$N.txt $s $p > logs/forest_$N.log 2>&1; tail -n 1 logs/forest_$N.log; else echo "FAILED $N: $(grep -E "Error|inconsistent|assert" logs/build_$N.log | tail -n 1 | cut -c1-160)"; fi
done; echo "JOB END"' > logs/post_$T.log 2>&1 < /dev/null &
echo "$! core $core post8 $*" | tee -a pids.txt
