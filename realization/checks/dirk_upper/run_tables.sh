#!/bin/bash
# runs author_tables.py in pieces of under one minute each; output appended to author_tables.log
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while read -r a; do
  s=$(date +%s)
  if timeout 58 python3 author_tables.py $a >> author_tables.log 2> tmp/err_${a// /_}.txt; then echo "done $a $(( $(date +%s)-s ))s"; else echo "NOT FINISHED $a $(( $(date +%s)-s ))s"; tail -2 tmp/err_${a// /_}.txt; fi
done
