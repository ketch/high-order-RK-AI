#!/bin/bash
# Certificate with all rooted trees through order 17, and all controls; one after the other on one core.   bash run_all.sh CORE METHOD_FILE
set -e
ulimit -v 12000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { taskset -c "$CORE" python3 "$@"; }
CORE=$1; F=$2
run certify.py "$F" out=cert_s29_p17_first.txt trees=17 > certify_first.log 2>&1
for k in shift moment const_M $(seq -f const_%g 0 24); do run certify.py "$F" control=$k; done > controls_refused.log 2>&1
for k in E H M k3right mix k3left node equal diag; do run certify.py "$F" control=$k trees=17 > control_$k.log 2>&1; done
echo finished > finished.txt
