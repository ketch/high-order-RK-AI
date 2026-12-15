#!/bin/sh
# Keep the high-precision numerical factors in the user-selected output directory.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
out=${1:?Give an output directory for the computed factors}
mkdir -p "$out"
out=$(cd "$out" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
run() { python3 -B "$here/../order14-24/interior/end_checks/limited.py" 59 python3 -B "$@"; }
run "$here/../order50/predictor.py" "$work/seed.json"
for side in forward adjoint; do
    bits=8192
    if [ "$side" = forward ]; then bits=16384; fi
    run "$here/export.py" charts "$side" "$work/seed.json" "$work"
    run "$here/export.py" moves "$side" "$work/seed.json" "$work" --bits "$bits"
    run "$here/physical.py" signed "$work/$side"
done
run "$here/factored.py" "$work"
for side in forward adjoint; do
    cp "$work/$side.signed" "$work/$side.nodes" "$out/"
done
