#!/bin/sh
# Usage: sh validate_modp.sh SRC BUILD EQS_JSON
set -eu
src=$1; w=$2; eqs=$3; here=$(cd "$(dirname "$0")" && pwd)
export INTERIOR_POLY="$w/p.so" QUOTIENT_LIB="$w/q.so" LAST_RESIDUE="$w/r.so" ROUND5_INTERP="$w/interp.so"
cd "$src/bb/round6"
export PYTHONPATH=iib:../round5:..:../../interior:../.. PYTHONDONTWRITEBYTECODE=1
python3 "$here/validate_modp.py" "$eqs" "$here"
