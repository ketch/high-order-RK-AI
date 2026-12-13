#!/bin/sh
# Usage: sh run_export.sh SRC BUILD OUT   (SRC = copy of cgpt/order14-24, BUILD = round-five build directory)
set -eu
src=$1; w=$2; out=$3; here=$(cd "$(dirname "$0")" && pwd)
export INTERIOR_POLY="$w/p.so" QUOTIENT_LIB="$w/q.so" LAST_RESIDUE="$w/r.so" ROUND5_INTERP="$w/interp.so"
cd "$src/bb/round6"
export PYTHONPATH=iib:../round5:..:../../interior:../.. PYTHONDONTWRITEBYTECODE=1
python3 "$here/export_iib.py" >| "$out"
