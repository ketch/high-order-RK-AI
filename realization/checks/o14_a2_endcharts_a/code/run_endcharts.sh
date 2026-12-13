#!/bin/sh
# One-end chart subset of cgpt/order14-24/interior/run_all.sh, run on a copy (argument: the copy's order14-24 folder).
# Same commands in the same order, up to and including the comparison of the regenerated factor files;
# last_pair/run_checks.sh (pair tests) is not run.
# Unlike the original, a failing step is recorded ("STEP FAILED") and the run continues, and every step is
# wrapped in /usr/bin/time -v (wall time and peak resident memory, "### TIME" lines).
# Environment: PKG_CONFIG_PATH / LD_LIBRARY_PATH must point to FLINT 3; PY = python with SymPy >= 1.13;
# LIMIT_SCALE multiplies the wall-time budgets of end_checks/limited.py (its 820 MiB resident cap is unchanged).
cd "$1/interior" || exit 2
PY=${PY:-python3}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=.
work=$(mktemp -d ./build.XXXXXX)
trap 'rm -rf "$work"' EXIT
step() { echo "### STEP: $*" >&2
  /usr/bin/time -f "### TIME wall=%e s maxrss=%M KB: $*" "$@"; rc=$?
  echo "### END rc=$rc: $*" >&2; [ $rc -eq 0 ] || echo "### STEP FAILED: $*" >&2; }
L() { b=$1; shift; b=$($PY -c "print($b*${LIMIT_SCALE:-1})"); step $PY end_checks/limited.py "$b" "$@"; }
export INTERIOR_POLY="$work/poly.so"
step cc -std=c11 -shared -fPIC -O2 $(pkg-config --cflags flint) poly.c $(pkg-config --libs flint) -o "$INTERIOR_POLY"
export QUOTIENT_LIB="$work/quotient.so"
step cc -std=c11 -shared -fPIC -O2 $(pkg-config --cflags flint) ../quotient.c $(pkg-config --libs flint) -o "$QUOTIENT_LIB"
step $PY systems.py
echo '[X] exported rational polynomial systems reproduced, ten charts checked'
step $PY curves.py
step $PY exceptional.py
step $PY points.py
step $PY controls.py
step $PY ../tableaux.py
step $PY stored.py
export END_FACTOR_DIR="$work/factors"
mkdir "$END_FACTOR_DIR"
step $PY end_checks/boundaries.py
step $PY end_checks/euler.py
step $PY end_checks/orbits.py
step $PY end_checks/ordinary.py
L 160 $PY -u end_checks/plane_fibres.py Ib F2
for state in IIa IIb; do L 160 $PY -u end_checks/compact_projection.py "$state"; done
L 165 $PY -u end_checks/free_boundary.py
for branch in 2 3; do L 145 $PY -u end_checks/isolated_pencils.py "$branch"; done
for state in Ib IIa IIb; do L 285 $PY -u end_checks/coupled_fibres.py "$state"; done
export CENTRAL_DET="$work/central-det"
step cc -std=c11 -O2 $(pkg-config --cflags flint) end_checks/central_det.c $(pkg-config --libs flint) -o "$CENTRAL_DET"
L 75 $PY -u end_checks/central_jets.py
for node in 1/2 2/3; do L 90 $PY -u end_checks/central_slice.py "$node"; done
step $PY end_checks/remaining.py
step $PY end_checks/resultant_controls.py
step $PY end_checks/coincident.py
step $PY end_checks/free_slices.py
step $PY end_checks/hankel_faces.py
step $PY end_checks/evaluation_normal.py
step $PY end_checks/one_variable_prefix.py
step $PY end_checks/main_controls.py
step $PY end_checks/flag_cubic.py
L 75 $PY -u end_checks/distinguished.py
L 90 $PY -u end_checks/three_atoms.py
L 60 $PY -u end_checks/prefix_invariant.py
export CENTRAL_COVER="$work/central-cover"
step cc -std=c11 -O2 $(pkg-config --cflags flint) end_checks/central_cover.c $(pkg-config --libs flint) -o "$CENTRAL_COVER"
L 120 $PY -u end_checks/central_cover.py
step diff -rq end_checks/factors "$END_FACTOR_DIR"
echo '### runner finished' >&2
