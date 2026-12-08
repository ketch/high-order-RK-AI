#!/bin/bash
# All rooted trees through order 16 and the controls that test trees; one after the other on one core.   bash run_trees.sh CORE METHOD_DIR
set -e
ulimit -v 12000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for m in small first; do taskset -c "$1" python3 certify.py "$2/s26_p16_$m.txt" out=cert_s26_p16_$m.txt trees=16 > certify_$m.log 2>&1; done
for k in T1 T3 M k3right k3left node diag; do taskset -c "$1" python3 certify.py "$2/s26_p16_small.txt" control=$k trees=16 > control_$k.log 2>&1; done
echo finished > finished.txt
