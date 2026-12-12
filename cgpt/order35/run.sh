#!/bin/sh
# Rebuild the seed certificates, the selected tableau and its separate series test.
set -eu
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 DPS=185
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
here=cgpt/order35
seed=realization/checks/order14_nonlinear
run() {
    python3 -B cgpt/order14-24/interior/end_checks/limited.py 58 python3 -B "$@"
}
run "$seed/certify.py" "$seed/../../../search/solutions/s25_p14_realization_small.txt" "$work/seed14.txt" 195
run cgpt/order33/seed18.py "$work/seed18.txt"
run "$here/method35.py" "$work" "$work/tableau.txt"
# removed 2026-12-12 (non-record methods; see realization/cleanup/METHODS.md): search/solutions/s158_p35_dense19_1.txt; this comparison fails
cmp "$work/tableau.txt" "search/solutions/s158_p35_dense19_1.txt"
echo 'Reconstructed tableau matches the stored file byte for byte.'
run realization/explicit33/series_test_dps.py "$work/tableau.txt" 158 35
