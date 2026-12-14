#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
run() { python3 -B "$root/cgpt/order14-24/interior/end_checks/limited.py" 59 python3 -B "$@"; }
file=s266_p50_rational_1.txt
run "$here/predictor.py" "$work/predictor.json"
run "$here/method.py" "$work/predictor.json" "$work/$file"
cmp "$work/$file" "$root/search/solutions/$file"
echo "Reproduced every byte of $file"
for seed in 17 43 101; do
    run "$here/audit.py" "$root/search/solutions/$file" "$seed"
done
