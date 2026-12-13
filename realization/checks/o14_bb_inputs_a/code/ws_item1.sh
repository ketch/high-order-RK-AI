#!/bin/bash
# Checker A, B-B inputs: rerun ChatGPT's bb/ scripts for the I-beta and II-alpha guards and witnesses on a
# copy of cgpt/order14-24 (B/src/order14-24, verified against ../src_manifest.sha256).
# Usage: ws_item1.sh build | chain STATE CPU   (writes logs to B/logs/item1_*.log; PIDs to B/pids.txt)
set -eu
B=$HOME/rk_o14_bb_inputs_a
E=$HOME/rk_msolve/env; export PKG_CONFIG_PATH=$E/lib/pkgconfig LD_RUN_PATH=$E/lib LD_LIBRARY_PATH=$E/lib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
S=$B/src/order14-24
W=$B/w/item1
mkdir -p $W $B/logs
export TMPDIR=$W INTERIOR_POLY=$W/poly.so QUOTIENT_LIB=$W/quo.so LAST_RESIDUE=$W/res.so
case $1 in
  build)
    cd $S/interior
    cc -O2 -shared -fPIC $(pkg-config --cflags flint) poly.c $(pkg-config --libs flint) -o $INTERIOR_POLY
    cc -O2 -shared -fPIC $(pkg-config --cflags flint) ../quotient.c $(pkg-config --libs flint) -o $QUOTIENT_LIB
    cc -O2 -shared -fPIC $(pkg-config --cflags flint) last_pair/residue.c $(pkg-config --libs flint) -o $LAST_RESIDUE
    echo built ;;
  chain)
    st=$2; cpu=$3
    cmd="cd $S/interior && ulimit -v $((16*1048576)) && for s in regular_b singular_b scales verticals pencil_lines; do echo \"=== \$s $st\"; /usr/bin/time -v taskset -c $cpu python3 -u ../bb/\$s.py $st 2>&1 || echo \"=== FAILED \$s\"; done; echo '=== round4_degrees'; /usr/bin/time -v taskset -c $cpu python3 -u ../bb/round4_degrees.py $st 2>&1 || echo '=== FAILED round4_degrees'; echo '=== chain done'"
    nohup setsid bash -c "$cmd" > $B/logs/item1_$st.log 2>&1 < /dev/null &
    echo "item1_$st $!" >> $B/pids.txt ;;
  misc)
    cpu=$2
    cmd="cd $S/interior && ulimit -v $((16*1048576)) && for s in export controls ia_finite; do echo \"=== \$s\"; /usr/bin/time -v taskset -c $cpu python3 -u ../bb/\$s.py 2>&1 || echo \"=== FAILED \$s\"; done; echo '=== round4_degrees Ia'; /usr/bin/time -v taskset -c $cpu python3 -u ../bb/round4_degrees.py Ia 2>&1 || echo FAILED; echo '=== chain done'"
    nohup setsid bash -c "$cmd" > $B/logs/item1_misc.log 2>&1 < /dev/null &
    echo "item1_misc $!" >> $B/pids.txt ;;
esac
