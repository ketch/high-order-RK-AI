#!/bin/sh
# Default to checking each shortest reported tableau, sequentially.
set -eu
cd "$(dirname "$0")/../.."
here=cgpt/reduced33-38
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 DPS=185
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
run() { python3 -B cgpt/order14-24/interior/end_checks/limited.py 58 python3 -B "$@"; }
if [ "$#" -eq 0 ]; then set -- 33 34 35 36 37 38; fi
case " $* " in
    *" 33 "*) run realization/checks/order14_nonlinear/certify.py realization/checks/order14_nonlinear/cert_s25_p14_small.txt "$work/seed14.txt" 195 ;;
esac
run cgpt/order33/seed18.py "$work/seed18.txt"
run "$here/reflect.py" "$work"
check() {
    order=$1; stages=$2; degree=$3; shift 3
    case "$order" in
        37|38) count=$(( 27 - degree )); DPS=260 ;;
        *) count=dense17; DPS=185 ;;
    esac
    run "$here/dense18.py" "$work" "$count" "$work/predictor.json"
    set -- "$@" "block=$work/predictor.json" "adj=$work/adjoint.json"
    run "$here/reduce.py" "$order" "$work" "$degree" "$work" "$@" prepare
    run "$here/reduce.py" "$order" "$work" "$degree" "$work" "$@"
    name=s${stages}_p${order}_reduced_1.txt
    cmp "$work/$name" "search/solutions/$name"
    echo "Byte-for-byte reconstruction passed for $name"
    run "$here/audit.py" "$work/$name" "$stages" "$order"
    for trial in 1 2 3; do
        run "$here/series.py" "$work/$name" "$stages" "$order" "$trial"
    done
}
for p do
    case "$p" in
        33) check 33 126 14 ;;
        34) check 34 134 15 tight ;;
        35) check 35 140 16 tight ;;
        36) check 36 148 17 tight ;;
        37) check 37 157 17 direct tight ;;
        38) check 38 166 18 direct tight ;;
        *) exit 2 ;;
    esac
done
