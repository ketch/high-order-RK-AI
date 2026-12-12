#!/bin/sh
# Rebuild the seed certificates, the selected tableau and its separate series test.
set -eu
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 DPS=185
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
here=cgpt/order33
seed=realization/checks/order14_nonlinear
case "${1:-127}" in
    127) stages=127; set -- ;;
    128) stages=128; set -- --control ;;
    *) echo "Usage: sh $here/run.sh [127|128]" >&2; exit 2 ;;
esac
run() {
    python3 -B cgpt/order14-24/interior/end_checks/limited.py 58 python3 -B "$@"
}
run "$seed/certify.py" "$seed/../../../search/solutions/s25_p14_realization_small.txt" "$work/seed14.txt" 195
run "$here/seed18.py" "$work/seed18.txt"
run "$here/method.py" "$work" "$@" --output "$work/tableau.txt"
cmp "$work/tableau.txt" "search/solutions/s${stages}_p33_dense17_1.txt"
echo 'Reconstructed tableau matches the stored file byte for byte.'
run realization/explicit33/series_test_dps.py "$work/tableau.txt" "$stages" 33
