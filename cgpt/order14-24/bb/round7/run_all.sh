#!/bin/sh
# Single-threaded, read-only with respect to pilot files and prior builds.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case "${1:-quick}" in
  quick)
    node --single-threaded --max-old-space-size=512 boundary.js
    python3 controls.py
    ;;
  compare)
    python3 compare.py "${2:?supply the pilot data directory}"
    ;;
  archives)
    python3 controls.py "${2:?supply the inverse archive directory}"
    ;;
  replay)
    w=${2:?supply an absolute path to the round-five build}
    data=${3:?supply an absolute path to the pilot files}
    export INTERIOR_POLY="$w/p.so" QUOTIENT_LIB="$w/q.so" LAST_RESIDUE="$w/r.so" ROUND5_INTERP="$w/interp.so"
    cd ../round6
    export PYTHONPATH=../round5:..:../../interior:../..
    python3 -u iib/fit.py "$data/points-${4:-1000003}.json"
    ;;
  *) echo 'expected quick, compare, archives or replay' >&2; exit 2;;
esac
