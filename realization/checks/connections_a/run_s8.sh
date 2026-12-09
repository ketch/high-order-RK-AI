#!/bin/zsh
# Reruns the eight-stage depth-6 runs of depth_search_p6_s8.log (seed 2, logged start counts), three at a time.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${0:A:h}
runs=(
"2,2,1,1,1 12" "2,1,2,1,1 12" "2,1,1,2,1 12" "2,1,1,1,2 9" "1,2,2,1,1 12"
"1,2,1,2,1 12" "1,2,1,1,2 9" "1,1,2,2,1 12" "1,1,2,1,2 10" "1,1,1,2,2 10"
"3,1,1,1,1 12" "1,3,1,1,1 9" "1,1,3,1,1 10" "1,1,1,3,1 12" "1,1,1,1,3 9")
n=0
for r in $runs; do
  w=${r% *}; k=${r#* }
  python3 rerun_depth_search.py 6 $w $k 2 >| s8_${w//,/}.log 2>&1 &
  n=$((n+1)); if (( n % 3 == 0 )); then wait; fi
done
wait
