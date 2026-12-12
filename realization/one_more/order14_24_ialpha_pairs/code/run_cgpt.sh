#!/bin/sh
# ChatGPT round-5 eigenline check (modified copy eigenlines_open.py) in a copy of cgpt/order14-24.
set -eu
E=$HOME/rk_msolve/env
export PKG_CONFIG_PATH=$E/lib/pkgconfig LD_RUN_PATH=$E/lib LD_LIBRARY_PATH=$E/lib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$HOME/rk_o14_ialpha_pairs/cgpt_work
mkdir -p $work
cd $HOME/rk_o14_ialpha_pairs/cgpt_copy/order14-24
d=bb/round5
export INTERIOR_POLY="$work/p.so" QUOTIENT_LIB="$work/q.so" LAST_RESIDUE="$work/r.so" ROUND5_INTERP="$work/interp.so"
date; sh $d/build.sh $work; echo built; date
gzip -dc $d/ia-inverse.txt.gz > $work/identity
python3 $d/export.py Ia > $work/Ia; echo exported; date
$work/factor < $work/identity > $work/factors; echo factored; date
python3 $d/eigenlines_open.py $work
echo EIGENLINES DONE; date
