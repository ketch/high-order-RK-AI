#!/bin/sh
# Recreate the real enclosures in a private temporary directory, then compare the archive.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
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
    for start in 0 96 192 288; do
        run "$here/physical.py" columns "$work/$side" "$start" "$((start + 96))"
    done
done
for start in 0 48 96 144 192 240 288; do
    run "$here/ordinary.py" forward "$work" "$start" "$((start+24))"
done
run "$here/ordinary.py" forward "$work" 336 360 380 404
run "$here/ordinary.py" right "$work"
file=s769_p100_rational_1.txt
run "$here/ordinary.py" merge "$work" "$work/$file"
cmp "$work/$file" "$here/../../search/solutions/$file"
echo "Reproduced every byte of $file"
run "$here/check_decimals.py" "$work/$file"
run "$here/factored.py" "$work"
