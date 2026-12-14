#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
case "${1:-}" in
    round5|round5-exact|round5-residues)
        work=$(mktemp -d "${TMPDIR:-/tmp}/rk-round5.XXXXXX")
        trap 'rm -rf "$work"' EXIT
        sh bb/round5/checks.sh "$work" "$1"
        exit
        ;;
esac
if [ "${1:-}" = round3 ] || [ "${1:-}" = round4 ]; then
    cd interior
    export TMPDIR=.
    work=$(mktemp -d ./round3-build.XXXXXX)
    trap 'rm -rf "$work"' EXIT
    export INTERIOR_POLY="$work/poly.so" QUOTIENT_LIB="$work/quo.so" LAST_RESIDUE="$work/res.so"
    build_shared() {
        cc -O2 -shared -fPIC $(pkg-config --cflags flint) "$1" $(pkg-config --libs flint) -o "$2"
    }
    build_shared poly.c "$INTERIOR_POLY"
    build_shared ../quotient.c "$QUOTIENT_LIB"
    build_shared last_pair/residue.c "$LAST_RESIDUE"
    if [ "$1" = round4 ]; then sh round4/checks.sh "$work"; else sh last_pair/round3.sh "$work"; fi
    exit
fi
export TMPDIR=.
work=$(mktemp -d ./build.XXXXXX)
trap 'rm -rf "$work"' EXIT
export MOD_PROJECTION="$work/projection-mod"
export ELIM_EXE="$work/eliminate" SPLIT_EXE="$work/splitnorm" FACTOR_EXE="$work/factor-norm"
export RANK_EXE="$work/rank" QUOTIENT_LIB="$work/quotient.so"
cc -std=c11 -O2 $(pkg-config --cflags flint) rank.c $(pkg-config --libs flint) -o "$RANK_EXE"
cc -std=c11 -shared -fPIC -O2 $(pkg-config --cflags flint) quotient.c $(pkg-config --libs flint) -o "$QUOTIENT_LIB"
cc -std=c11 -O2 $(pkg-config --cflags flint) eliminate.c $(pkg-config --libs flint) -o "$ELIM_EXE"
cc -std=c11 -O2 $(pkg-config --cflags flint) splitnorm.c $(pkg-config --libs flint) -o "$SPLIT_EXE"
cc -std=c11 -O2 $(pkg-config --cflags flint) factor_norm.c $(pkg-config --libs flint) -o "$FACTOR_EXE"
cc -std=c11 -O2 $(pkg-config --cflags flint) projection_mod.c $(pkg-config --libs flint) -o "$MOD_PROJECTION"
python3 check.py
python3 mixed_beta.py 12 10
python3 drop.py
python3 tableaux.py
python3 coupling.py
python3 double_controls.py
python3 prefix.py
python3 bridge.py
python3 boundary_pencil.py
python3 planted.py
python3 rank_five.py
python3 endpoint_pair.py
python3 state_norms.py
python3 beta_norm.py 1
python3 beta_norm.py 2
python3 alpha_pencil.py
for state in Ib IIa
do
    python3 pencil.py 1 "$state"
    python3 pencil.py 2 "$state"
done
python3 endpoint_places.py
python3 ii_shape.py
./interior/run_all.sh > interior/checks.log
cat interior/checks.log

sh ./run_all.sh round4

sh ./run_all.sh round5
