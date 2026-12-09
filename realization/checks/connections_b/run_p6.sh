#!/bin/zsh
# Checker b: depth-6 searches, all profiles; each process stops after 45 s.
cd ${0:A:h}
s=$1   # 7 or 8
seed=$2
python3 - "$s" <<'PY' | while read prof; do OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 dsearch.py 6 $prof 200 $seed 45; done
import itertools, sys
s = int(sys.argv[1])
for w in itertools.product(range(1, 4), repeat=5):
    if sum(w) == s - 1: print(",".join(map(str, w)))
PY
