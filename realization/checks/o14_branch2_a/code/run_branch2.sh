#!/bin/sh
# Branch-2 subset of cgpt/order14-24/interior/run_all.sh and last_pair/run_checks.sh, run on a copy.
# Same commands in the same order; B-B, branch-3-only (A2) and round-three steps are omitted.
# Unlike the original, a failing step is recorded ("STEP FAILED") and the run continues.
# Environment: PKG_CONFIG_PATH/LD_LIBRARY_PATH must point to FLINT 3; LIMIT_SCALE multiplies
# the wall-time budgets of end_checks/limited.py (the 820 MiB resident cap is unchanged).
cd "$1/interior" || exit 2
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=.
work=$(mktemp -d ./build.XXXXXX)
trap 'rm -rf "$work"' EXIT
step() { t0=$(date +%s); echo "### STEP: $*" >&2; "$@"; rc=$?; t1=$(date +%s);
  echo "### END rc=$rc wall=$((t1 - t0))s: $*" >&2; [ $rc -eq 0 ] || echo "### STEP FAILED: $*" >&2; }
L() { b=$1; shift; b=$(python3 -c "print($b*${LIMIT_SCALE:-1})"); step python3 end_checks/limited.py "$b" "$@"; }
export INTERIOR_POLY="$work/poly.so"
step cc -std=c11 -shared -fPIC -O2 $(pkg-config --cflags flint) poly.c $(pkg-config --libs flint) -o "$INTERIOR_POLY"
export QUOTIENT_LIB="$work/quotient.so"
step cc -std=c11 -shared -fPIC -O2 $(pkg-config --cflags flint) ../quotient.c $(pkg-config --libs flint) -o "$QUOTIENT_LIB"
step python3 systems.py
step python3 curves.py
step python3 exceptional.py
step python3 points.py
step python3 controls.py
step python3 ../tableaux.py
step python3 stored.py
export END_FACTOR_DIR="$work/factors"
mkdir "$END_FACTOR_DIR"
step python3 end_checks/boundaries.py
step python3 end_checks/euler.py
step python3 end_checks/orbits.py
step python3 end_checks/ordinary.py
L 160 python3 -u end_checks/plane_fibres.py Ib F2
for state in IIa IIb; do L 160 python3 -u end_checks/compact_projection.py "$state"; done
L 165 python3 -u end_checks/free_boundary.py
for branch in 2 3; do L 145 python3 -u end_checks/isolated_pencils.py "$branch"; done
for state in Ib IIa IIb; do L 285 python3 -u end_checks/coupled_fibres.py "$state"; done
export CENTRAL_DET="$work/central-det"
step cc -std=c11 -O2 $(pkg-config --cflags flint) end_checks/central_det.c $(pkg-config --libs flint) -o "$CENTRAL_DET"
L 75 python3 -u end_checks/central_jets.py
for node in 1/2 2/3; do L 90 python3 -u end_checks/central_slice.py "$node"; done
step python3 end_checks/remaining.py
step python3 end_checks/resultant_controls.py
step python3 end_checks/coincident.py
step python3 end_checks/free_slices.py
step python3 end_checks/hankel_faces.py
step python3 end_checks/evaluation_normal.py
step python3 end_checks/one_variable_prefix.py
step python3 end_checks/main_controls.py
step python3 end_checks/flag_cubic.py
L 75 python3 -u end_checks/distinguished.py
L 90 python3 -u end_checks/three_atoms.py
L 60 python3 -u end_checks/prefix_invariant.py
export CENTRAL_COVER="$work/central-cover"
step cc -std=c11 -O2 $(pkg-config --cflags flint) end_checks/central_cover.c $(pkg-config --libs flint) -o "$CENTRAL_COVER"
L 120 python3 -u end_checks/central_cover.py
step diff -rq end_checks/factors "$END_FACTOR_DIR"
# ---- last_pair/run_checks.sh, branch-2 (A1) parts only
scratch=$work
step cc -O3 $(pkg-config --cflags flint) last_pair/project.c $(pkg-config --libs flint) -o "$scratch/regular-project"
export LAST_RESIDUE="$scratch/last-residue.so"
step cc -O3 -shared -fPIC $(pkg-config --cflags flint) last_pair/residue.c $(pkg-config --libs flint) -o "$LAST_RESIDUE"
step python3 last_pair/normal.py "$scratch/regular-normal"
for prime in 65537 786433; do
    L 90 "$scratch/regular-project" "$scratch/regular-normal" "$prime" "$scratch/regular-projection" "$scratch/regular-disc"
    L 90 python3 last_pair/regular_fibre.py "$prime" "$scratch/regular-projection" "$scratch/regular-normal"
    L 90 python3 -u last_pair/multiple.py "$prime" "$scratch/regular-projection" "$scratch/regular-normal" "$scratch/regular-disc"
done
L 235 python3 -u last_pair/shape_degree.py
L 120 python3 -u last_pair/rank_locus.py
# last_pair/flags.sh
export FLAG_DEGREES="$scratch/flag-degrees.so"
step cc -O3 -shared -fPIC $(pkg-config --cflags flint) last_pair/flag_degrees.c $(pkg-config --libs flint) -o "$FLAG_DEGREES"
rows="$scratch/flag-degrees.log"; : > "$rows"
for subset in 12 13 14 15 23 24 25 34 35 45 123 124 125 134 135 145 234 235 245 345 1234 1235 1245 1345 2345; do
    L 150 python3 -u last_pair/flags.py "$subset" >> "$rows"
done
echo '[X] coordinates 12345 moving degree 123' >> "$rows"
cat "$rows"
step python3 last_pair/flags.py total "$rows"
# last_pair/jets.sh
export LOCAL_JETS="$scratch/local-jets.so"
step cc -O2 -shared -fPIC $(pkg-config --cflags flint) last_pair/jets.c $(pkg-config --libs flint) -o "$LOCAL_JETS"
for i in $(seq 0 15); do L 145 python3 -u last_pair/fixed_bases.py "$i" "$scratch/regular-normal"; done
report="$scratch/local-orders.log"; : > "$report"
for k in 0 1 1/2 3/2 5/6 5/3 2 inf; do
  pc=0; if [ "$k" = 1 ]; then pc=1; fi
  export NORMAL_ORDERS=$pc; L 135 python3 -u last_pair/rational_jets.py "$k" all >> "$report"
done
export NORMAL_ORDERS=1; L 130 python3 -u last_pair/algebraic_jets.py 1 all >> "$report"
unset NORMAL_ORDERS; L 120 python3 -u last_pair/algebraic_jets.py 5 >> "$report"
cat "$report"
step python3 last_pair/jet_total.py "$report"
L 145 python3 -u last_pair/reduction_fibres.py "$report" "$scratch/regular-projection" 786433
L 120 python3 -u last_pair/layer_cover.py "$scratch/regular-projection" 786433
echo '### branch-2 runner finished'
