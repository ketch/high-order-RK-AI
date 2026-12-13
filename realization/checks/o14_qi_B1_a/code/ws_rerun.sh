#!/bin/bash
# Check A of task B1 (II-beta/II-beta source cover): rerun ChatGPT's scripts for the II-beta sections of
# bb/README.md, bb/first-pivot-proof.md, round3.md (component list) and round4.md (whole line k = 2X+3)
# on a copy of cgpt/order14-24 (B/src/order14-24, verified against B/src_manifest.sha256).
# Usage: ws_rerun.sh build | chainA CPU | chainB CPU
# Logs to B/logs/rerun_*.log, PIDs to B/pids.txt. Python: the python-flint 0.9 venv of an earlier check (read only).
set -eu
B=$HOME/rk_o14_qi_B1_a
E=$HOME/rk_msolve/env
export PATH=$HOME/rk_cgpt_o14_r8_a/venv/bin:$PATH
export PKG_CONFIG_PATH=$E/lib/pkgconfig LD_RUN_PATH=$E/lib LD_LIBRARY_PATH=$E/lib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
S=$B/src/order14-24
W=$B/w/rerun
mkdir -p $W $B/logs
export TMPDIR=$W INTERIOR_POLY=$W/poly.so QUOTIENT_LIB=$W/quo.so LAST_RESIDUE=$W/res.so BB_GRID=$W/bb-grid.so
case $1 in
  build)
    cd $S/interior
    cc -O2 -shared -fPIC $(pkg-config --cflags flint) poly.c $(pkg-config --libs flint) -o $INTERIOR_POLY
    cc -O2 -shared -fPIC $(pkg-config --cflags flint) ../quotient.c $(pkg-config --libs flint) -o $QUOTIENT_LIB
    cc -O2 -shared -fPIC $(pkg-config --cflags flint) last_pair/residue.c $(pkg-config --libs flint) -o $LAST_RESIDUE
    cc -O3 -shared -fPIC $(pkg-config --cflags flint) ../bb/grid.c $(pkg-config --libs flint) -o $BB_GRID
    echo built ;;
  chainA)
    cpu=$2
    cmd="cd $S/interior && ulimit -v $((16*1048576)) && R() { echo \"=== \$*\"; /usr/bin/time -v taskset -c $cpu python3 -u \"\$@\" 2>&1 || echo \"=== FAILED \$*\"; };
      R ../bb/export.py; R ../bb/controls.py; R ../bb/iib_shape.py; R ../bb/exceptional_rank.py;
      R ../bb/iib_zero.py D; R ../bb/iib_zero.py T; R ../bb/exceptional_elim.py '6*a - 5'; R ../bb/exceptional_elim.py '2*a - 3';
      R ../bb/ordinary_rank.py; R ../bb/singular_ordinary.py; R ../bb/late_pivots.py; R ../bb/node_collisions.py; R ../bb/opening_lines.py;
      R ../bb/round3_components.py; R ../bb/round3_first_pivot.py; R ../bb/round4_line.py; echo '=== chain done'"
    nohup setsid bash -c "$cmd" > $B/logs/rerun_A.log 2>&1 < /dev/null &
    echo "rerun_A $!" >> $B/pids.txt ;;
  chainB)
    cpu=$2
    cmd="cd $S/interior && ulimit -v $((16*1048576)) && R() { echo \"=== \$*\"; /usr/bin/time -v taskset -c $cpu python3 -u \"\$@\" 2>&1 || echo \"=== FAILED \$*\"; };
      R ../bb/quadratic.py prepare $W/quadratic.json; R ../bb/quadratic.py 0 $W/quadratic.json;
      R ../bb/quadratic.py 1; R ../bb/quadratic.py 2; R ../bb/quadratic.py 3; echo '=== chain done'"
    nohup setsid bash -c "$cmd" > $B/logs/rerun_B.log 2>&1 < /dev/null &
    echo "rerun_B $!" >> $B/pids.txt ;;
esac
