#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 DPS=185
run() { python3 -B cgpt/order14-24/interior/end_checks/limited.py 58 python3 -B "$@"; }
src=cgpt/reduced33-38
run cgpt/order33/seed18.py "$work/seed18.txt"
run "$src/reflect.py" "$work"
run "$src/dense18.py" "$work" dense17 "$work/predictor.json"
set -- "$src/reduce.py" 36 "$work" 17 "$work" tight "block=$work/predictor.json" "adj=$work/adj.json" pencil36
run "$@" prepare
run "$@"
name=s147_p36_reduced_1.txt
cmp "$work/$name" "search/solutions/$name"
echo "147-stage tableau reproduced byte for byte."
run "$src/audit.py" "$work/$name" 147 36
for trial in 1 2 3; do run "$src/series.py" "$work/$name" 147 36 "$trial"; done
