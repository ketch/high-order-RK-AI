#!/bin/bash
# Order-11 searcher, 2026-12-04: projected deletion paths (hi/deletion_path.py) from the 7 stored 18-stage methods,
# stages 2-17, at most 600 steps each, on CPUs 20-27, 58-63. Output ~/rk_search/p11/delpath/.
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
OUT=~/rk_search/p11/delpath; mkdir -p $OUT; cd $OUT
echo "launcher pid $$" > pids.txt
SRC=~/rk_search/o11s_v2/search; PY=~/rk_search/venv/bin/python
JOBS=(); for f in $(ls sols/s18_p11_nsgeo_*.txt); do for st in $(seq 2 17); do JOBS+=("$f $st"); done; done
CPUS=(20 21 22 23 24 25 26 27 58 59 60 61 62 63)
for w in "${!CPUS[@]}"; do
  ( for ((i = w; i < ${#JOBS[@]}; i += ${#CPUS[@]})); do set -- ${JOBS[$i]}
      b=$(basename $1 .txt); b=${b#s18_p11_nsgeo_}
      taskset -c ${CPUS[$w]} nice -n 10 $PY -u $SRC/hi/deletion_path.py $1 $2 600 $OUT/end_$b $SRC > $OUT/log_${b}_stage$2.txt 2>&1
    done ) &
  echo "cpu ${CPUS[$w]} worker pid $!" >> pids.txt
done
wait
echo done > ALL_DONE
