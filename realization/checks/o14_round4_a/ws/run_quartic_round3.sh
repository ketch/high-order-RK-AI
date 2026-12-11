#!/bin/bash
# Rerun (on the copy in ../src) the round-three pieces that quartic-certificate.md relies on:
# boundary charges, monomial-section contacts, endpoint fibres, and the msolve prime-field unit basis.
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
export PATH=$HOME/rk_o14branches/venv/bin:$HOME/rk_msolve/inst/bin:$PATH
export PKG_CONFIG_PATH=$HOME/rk_msolve/env/lib/pkgconfig LD_LIBRARY_PATH=$HOME/rk_msolve/env/lib
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLINT_NUM_THREADS=1
work=$(readlink -f "$1"); mkdir -p "$work"
cd "$here/src/interior"
export TMPDIR="$work"
export INTERIOR_POLY="$work/poly.so" QUOTIENT_LIB="$work/quo.so" LAST_RESIDUE="$work/res.so"
build_shared() { cc -O2 -shared -fPIC $(pkg-config --cflags flint) "$1" $(pkg-config --libs flint) -o "$2"; }
build_shared poly.c "$INTERIOR_POLY"; build_shared ../quotient.c "$QUOTIENT_LIB"; build_shared last_pair/residue.c "$LAST_RESIDUE"
export A2_NORM_LIB="$work/round3-norm.so"; build_shared last_pair/a2_norm.c "$A2_NORM_LIB"
export SECTION_DET="$work/section-det"
cc -O2 $(pkg-config --cflags flint) last_pair/section_det.c $(pkg-config --libs flint) -o "$SECTION_DET"
run() { budget=$1; shift; python3 end_checks/limited.py "$budget" python3 -u "$@"; }
which msolve; msolve -h 2>&1 | head -3 || true
python3 last_pair/a2_solver_input.py both 65537 outer > "$work/round3-both.ms"
python3 end_checks/limited.py 300 msolve -g 2 -t 1 --random-seed 131 -f "$work/round3-both.ms" -o "$work/round3-both.out"
tail -n 1 "$work/round3-both.out"
test "$(tail -n 1 "$work/round3-both.out")" = '[1]:' && echo '[M] eleven-generator outer chart has unit basis at 65537'
run 300 last_pair/a2_quartic_boundary.py
for j in 2 3 4 5; do run 300 last_pair/a2_constant_contact.py "$j"; done
run 300 last_pair/a2_quartic_endpoints.py
echo "ALL DONE"
