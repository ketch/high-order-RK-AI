#!/bin/bash
# Rerun ChatGPT's round-four checks (copy in ../src) on the workstation, keeping the work directory.
# Same steps as src/run_all.sh round4 + src/interior/round4/checks.sh; the only change is that
# the work directory is kept (no trap rm) so that its files can be checked independently.
# usage: run_round4_keep.sh WORKDIR   (run from anywhere; pinned by the caller with taskset)
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
export PATH=$HOME/rk_o14branches/venv/bin:$PATH
export PKG_CONFIG_PATH=$HOME/rk_msolve/env/lib/pkgconfig
export LD_LIBRARY_PATH=$HOME/rk_msolve/env/lib
export LIBRARY_PATH=$HOME/rk_msolve/env/lib
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1
work=$(readlink -f "$1"); mkdir -p "$work"
cd "$here/src/interior"
export TMPDIR="$work"
export INTERIOR_POLY="$work/poly.so" QUOTIENT_LIB="$work/quo.so" LAST_RESIDUE="$work/res.so"
build_shared() { cc -O2 -shared -fPIC $(pkg-config --cflags flint) "$1" $(pkg-config --libs flint) -Wl,-rpath,$HOME/rk_msolve/env/lib -o "$2"; }
build_shared poly.c "$INTERIOR_POLY"
build_shared ../quotient.c "$QUOTIENT_LIB"
build_shared last_pair/residue.c "$LAST_RESIDUE"
sh round4/checks.sh "$work"
echo "ALL DONE"
