#!/bin/bash
# same steps as cgpt/order36-gap/run.sh, but with a kept work folder (for the adjoint and predictor files)
set -eu
ulimit -v 8000000; CORE=${CORE:?set CORE}
cd $HOME/rk_cgpt147_a/repo
work=$HOME/rk_cgpt147_a/work
mkdir -p $work
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 DPS=185
run() { taskset -c $CORE python3 -B cgpt/order14-24/interior/end_checks/limited.py 58 python3 -B "$@"; }
src=cgpt/reduced33-38
run cgpt/order33/seed18.py "$work/seed18.txt"
run "$src/reflect.py" "$work"
run "$src/dense18.py" "$work" dense17 "$work/predictor.json"
set -- "$src/reduce.py" 36 "$work" 17 "$work" tight "block=$work/predictor.json" "adj=$work/adj.json" pencil36
run "$@" prepare
run "$@"
cmp "$work/s147_p36_reduced_1.txt" search/solutions/s147_p36_reduced_1.txt && echo "kept run: byte for byte"
