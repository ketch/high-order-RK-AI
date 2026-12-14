#!/bin/sh
# The tested Homebrew build is HEAD-f5216f9 (its banner still reports 0.11.0).
# Reduce prime-field coefficients in a2_solver_input.py on every build.
# Run the exact lift verification and the two probabilistic rational GB checks separately.
set -eu
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR=.
work=$(mktemp -d ./a2-build.XXXXXX)
trap 'rm -rf "$work"' EXIT
export INTERIOR_POLY="$work/poly.so" QUOTIENT_LIB="$work/quo.so" LAST_RESIDUE="$work/res.so" CENTRAL_DET="$work/central-det"
cc -O2 -shared -fPIC $(pkg-config --cflags flint) poly.c $(pkg-config --libs flint) -o "$INTERIOR_POLY"
cc -O2 -shared -fPIC $(pkg-config --cflags flint) ../quotient.c $(pkg-config --libs flint) -o "$QUOTIENT_LIB"
cc -O2 -shared -fPIC $(pkg-config --cflags flint) last_pair/residue.c $(pkg-config --libs flint) -o "$LAST_RESIDUE"
cc -O2 $(pkg-config --cflags flint) end_checks/central_det.c $(pkg-config --libs flint) -o "$CENTRAL_DET"
for w in 2 1/4 1/5 3/5; do
    python3 end_checks/limited.py 60 python3 -u last_pair/a2_fibres.py "$w"
done
python3 -u last_pair/a2_quartic_tensor.py
python3 last_pair/a2_solver_input.py mixed 65537 middle > "$work/mixed"
python3 end_checks/limited.py 80 msolve -t 1 --random-seed 131 -f "$work/mixed" -o "$work/param"
python3 end_checks/limited.py 80 python3 -u last_pair/a2_lift.py "$work/param"
python3 last_pair/a2_solver_input.py both 0 outer > "$work/both"
for method in 0 2; do
    python3 end_checks/limited.py 110 msolve -g 2 --gb-lifting "$method" -l 2 -t 1 --random-seed 131 -f "$work/both" -o "$work/unit"
    test "$(tail -n 1 "$work/unit")" = '[1]:'
    echo "[H] msolve rational reconstruction method $method returned the unit basis"
    cat "$work/unit"
done
