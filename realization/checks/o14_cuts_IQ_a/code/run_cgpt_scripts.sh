#!/bin/bash
# Rerun ChatGPT's scripts that produce the cuts Q and I, the identity
# I Res(D,E)^3 J_4^15 = Res(F,B), and the J_4 != 0 chain, on a copy of
# cgpt/order14-24 (in ../repo/cgpt/order14-24 relative to this script's parent folder).
# Same environment as interior/run_all.sh; output to stdout.
# usage: run_cgpt_scripts.sh   (pinned by the caller with taskset)
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
export PATH=$HOME/rk_o14branches/venv/bin:$PATH
export PKG_CONFIG_PATH=$HOME/rk_msolve/env/lib/pkgconfig
export LD_LIBRARY_PATH=$HOME/rk_msolve/env/lib
export LIBRARY_PATH=$HOME/rk_msolve/env/lib
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1
python3 -c 'import sys,sympy,flint,numpy;print("python",sys.version.split()[0],"sympy",sympy.__version__,"python-flint",flint.__version__,"numpy",numpy.__version__)'
work="$here/work"; rm -rf "$work"; mkdir -p "$work/factors"
cd "$here/repo/cgpt/order14-24/interior"
export TMPDIR="$work"
export INTERIOR_POLY="$work/poly.so" QUOTIENT_LIB="$work/quo.so" LAST_RESIDUE="$work/res.so"
export END_FACTOR_DIR="$work/factors"
build_shared() { cc -O2 -shared -fPIC $(pkg-config --cflags flint) "$1" $(pkg-config --libs flint) -Wl,-rpath,$HOME/rk_msolve/env/lib -o "$2"; }
build_shared poly.c "$INTERIOR_POLY"
build_shared ../quotient.c "$QUOTIENT_LIB"
build_shared last_pair/residue.c "$LAST_RESIDUE"
for s in hankel_faces evaluation_normal one_variable_prefix flag_cubic distinguished three_atoms prefix_invariant; do
  echo "=== end_checks/$s.py"
  /usr/bin/time -f "time %e s, max RSS %M KB" python3 -u end_checks/$s.py
done
echo "=== last_pair/a2_round3.py"
/usr/bin/time -f "time %e s, max RSS %M KB" python3 -u last_pair/a2_round3.py
echo "=== recorded factor files"
for f in "$work"/factors/*.jsonl; do
  b=$(basename "$f")
  if [ -f end_checks/factors/$b ]; then
    if cmp -s <(sort "$f") <(sort end_checks/factors/$b); then echo "$b identical to archived";
    else echo "$b: $(sort "$f" | comm -23 - <(sort end_checks/factors/$b) | wc -l) lines not in archived"; fi
  else echo "$b (no archived copy)"; fi
done
echo "ALL DONE"
