#!/bin/bash
# post8j.sh CORE FILE.jsonl TAG FIRST LAST: lines of a solution file of j8.jl: j8hp.jl, seedq.py (several seeds until one works), build_n.py, both tests. Summary: logs/post_TAG.log.  PYTHON: interpreter with mpmath, gmpy2, numba, scipy
export core=$1 F=$2 T=$3 l0=$4 l1=$5; [ -e logs/post_$T.log ] && { echo exists; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MODE=0; ulimit -v 16000000
export JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; : ${PYTHON:?}
nohup setsid taskset -c $core timeout 20000 bash -c '
for l in $(seq $l0 $l1); do
  [ -z "$(sed -n ${l}p $F)" ] && continue; N=s20_47_${T}_$l; [ -e methods/$N.txt ] && continue
  timeout 1500 $JL j8hp.jl $F $l data/$N > logs/build_$N.log 2>&1 || { echo "FAILED $N: j8hp $(grep -E "ERROR|rror:" logs/build_$N.log | head -n 1 | cut -c1-150)"; continue; }
  k=0; for s in ../../../search/solutions/s13_p9_quadstruct_m13fix34_seed100_56.txt ../../../search/solutions/s13_p9_quadstruct_m13fix34_seed101_32.txt ../../../search/solutions/s13_p9_quadstruct_minpack_seed1001_1101.txt ../../../search/solutions/s13_p9_quadstruct_nsgeo_seed1001_402.txt ../../../search/solutions/s13_p9_quadstruct_nsgeo_seed1001_720.txt; do for r in 1 2 3; do k=$((k+1)); [ -e data/$N.seed ] || timeout 900 $PYTHON -u seedq.py data/$N.first.json $s data/$N.seed $((k*5+r)) > logs/seedq_${N}_$k.log 2>&1; done; done
  [ -e data/$N.seed ] || { echo "FAILED $N: no seed"; continue; }
  timeout 2400 $PYTHON -u build_n.py data/$N.json data/$N.first.json:data/$N.seed methods/$N.txt >> logs/build_$N.log 2>&1
  if [ -e methods/$N.txt ]; then grep joined logs/build_$N.log; echo "BUILT $N"; timeout 1800 $PYTHON forest_random.py methods/$N.txt 47 20 1 110 > logs/forest_$N.log 2>&1; tail -n 1 logs/forest_$N.log; timeout 1800 $PYTHON series_test_own.py methods/$N.txt 47 20 > logs/series_$N.log 2>&1; tail -n 4 logs/series_$N.log; else echo "FAILED $N: $(grep -E "Error|inconsistent|assert" logs/build_$N.log | tail -n 1 | cut -c1-200)"; fi
done; echo "JOB END"' > logs/post_$T.log 2>&1 < /dev/null &
echo "$! core $core post8j $*" | tee -a pids.txt
