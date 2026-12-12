#!/bin/bash
# usage: launch.sh core name cmd   (runs cmd inside ~/rk_cgpt39_40_a/repo with the FLINT environment, one core, 16 GB cap)
D=$HOME/rk_cgpt39_40_a
core=$1; name=$2; shift 2
cd $D/repo || exit 1
ulimit -v 16777216
export PKG_CONFIG_PATH=$HOME/rk_proofcheck/sing/lib/pkgconfig LD_LIBRARY_PATH=$HOME/rk_proofcheck/sing/lib TMPDIR=$D/tmp
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/usr/bin/time -v taskset -c $core bash -c "$*" > $D/logs/$name.log 2>&1
echo "exit $? : $name : $* : $(date)" >> $D/logs/status.txt
