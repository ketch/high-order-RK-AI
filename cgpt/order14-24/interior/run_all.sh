#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=.
work=$(mktemp -d ./build.XXXXXX)
trap 'rm -rf "$work"' EXIT
export INTERIOR_POLY="$work/poly.so"
cc -std=c11 -shared -fPIC -O2 $(pkg-config --cflags flint) poly.c $(pkg-config --libs flint) -o "$INTERIOR_POLY"
export QUOTIENT_LIB="$work/quotient.so"
cc -std=c11 -shared -fPIC -O2 $(pkg-config --cflags flint) ../quotient.c $(pkg-config --libs flint) -o "$QUOTIENT_LIB"
python3 systems.py
echo '[X] exported rational polynomial systems reproduced, ten charts checked'
python3 curves.py
python3 exceptional.py
python3 points.py
python3 controls.py
python3 ../tableaux.py
python3 stored.py
export END_FACTOR_DIR="$work/factors"
mkdir "$END_FACTOR_DIR"
python3 end_checks/boundaries.py
python3 end_checks/euler.py
python3 end_checks/orbits.py
python3 end_checks/ordinary.py
python3 end_checks/limited.py 160 python3 -u end_checks/plane_fibres.py Ib F2
for state in IIa IIb; do
    python3 end_checks/limited.py 160 python3 -u end_checks/compact_projection.py "$state"
done
python3 end_checks/limited.py 165 python3 -u end_checks/free_boundary.py
for branch in 2 3; do
    python3 end_checks/limited.py 145 python3 -u end_checks/isolated_pencils.py "$branch"
done
for state in Ib IIa IIb; do
    python3 end_checks/limited.py 285 python3 -u end_checks/coupled_fibres.py "$state"
done
export CENTRAL_DET="$work/central-det"
cc -std=c11 -O2 $(pkg-config --cflags flint) end_checks/central_det.c $(pkg-config --libs flint) -o "$CENTRAL_DET"
python3 end_checks/limited.py 75 python3 -u end_checks/central_jets.py
for node in 1/2 2/3; do
    python3 end_checks/limited.py 90 python3 -u end_checks/central_slice.py "$node"
done
python3 end_checks/remaining.py
python3 end_checks/resultant_controls.py
python3 end_checks/coincident.py
python3 end_checks/free_slices.py
python3 end_checks/hankel_faces.py
python3 end_checks/evaluation_normal.py
python3 end_checks/one_variable_prefix.py
python3 end_checks/main_controls.py
python3 end_checks/flag_cubic.py
python3 end_checks/limited.py 75 python3 -u end_checks/distinguished.py
python3 end_checks/limited.py 90 python3 -u end_checks/three_atoms.py
python3 end_checks/limited.py 60 python3 -u end_checks/prefix_invariant.py
export CENTRAL_COVER="$work/central-cover"
cc -std=c11 -O2 $(pkg-config --cflags flint) end_checks/central_cover.c $(pkg-config --libs flint) -o "$CENTRAL_COVER"
python3 end_checks/limited.py 120 python3 -u end_checks/central_cover.py
if [ "${REFRESH_END_FACTORS:-0}" = 1 ]; then
    mkdir -p end_checks/factors
    cp "$END_FACTOR_DIR"/*.jsonl end_checks/factors/
else
    diff -rq end_checks/factors "$END_FACTOR_DIR"
fi
sh last_pair/run_checks.sh "$work"
echo 'All branch 2, branch 3 and B-B checks passed.'
