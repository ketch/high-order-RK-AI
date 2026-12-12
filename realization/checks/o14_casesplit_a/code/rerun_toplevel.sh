#!/bin/sh
# Rerun the top-level part of cgpt/order14-24/run_all.sh (Sections 1-9 scripts) on a copy,
# one script at a time, with /usr/bin/time -v per script. Usage: rerun_toplevel.sh SRC_DIR
# (SRC_DIR is a copy of cgpt/order14-24 placed at <root>/cgpt/order14-24 so that tableaux.py
# finds <root>/realization/one_more/order12 and <root>/search/solutions).
set -eu
cd "$1"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=.
work=$(mktemp -d ./build.XXXXXX)
trap 'rm -rf "$work"' EXIT
export MOD_PROJECTION="$work/projection-mod"
export ELIM_EXE="$work/eliminate" SPLIT_EXE="$work/splitnorm" FACTOR_EXE="$work/factor-norm"
export RANK_EXE="$work/rank" QUOTIENT_LIB="$work/quotient.so"
FL="$(pkg-config --cflags flint)"; FLL="$(pkg-config --libs flint)"
cc -std=c11 -O2 $FL rank.c $FLL -o "$RANK_EXE"
cc -std=c11 -shared -fPIC -O2 $FL quotient.c $FLL -o "$QUOTIENT_LIB"
cc -std=c11 -O2 $FL eliminate.c $FLL -o "$ELIM_EXE"
cc -std=c11 -O2 $FL splitnorm.c $FLL -o "$SPLIT_EXE"
cc -std=c11 -O2 $FL factor_norm.c $FLL -o "$FACTOR_EXE"
cc -std=c11 -O2 $FL projection_mod.c $FLL -o "$MOD_PROJECTION"
run() { echo "### $*" >&2; /usr/bin/time -f "### time %e s, maxrss %M KB: $*" "$@"; }
run python3 check.py
run python3 mixed_beta.py 12 10
run python3 drop.py
run python3 tableaux.py
run python3 coupling.py
run python3 double_controls.py
run python3 prefix.py
run python3 bridge.py
run python3 boundary_pencil.py
run python3 planted.py
run python3 rank_five.py
run python3 endpoint_pair.py
run python3 state_norms.py
run python3 beta_norm.py 1
run python3 beta_norm.py 2
run python3 alpha_pencil.py
for state in Ib IIa; do run python3 pencil.py 1 "$state"; run python3 pencil.py 2 "$state"; done
run python3 endpoint_places.py
run python3 ii_shape.py
echo "### done" >&2
