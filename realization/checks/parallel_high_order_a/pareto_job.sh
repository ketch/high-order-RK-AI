#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ulimit -v 16000000
cd ~/rk_par_ho_chkA/realization/checks/parallel_high_order_a
PY="taskset -c $1 $HOME/rk_par_ho/venv/bin/python"
shift
while [ $# -gt 0 ]; do
  name=$1 p=$2 n=$3 lw=$4 g=$5 D=$6 W=$7; shift 7
  $PY rebuild.py ../../parallel/high_order patterns/$name.json $p $n $lw "$g"
  $PY mysched.py patterns/$name.json --D $D --W $W --tl 1200
  $PY mysched.py patterns/$name.json --D $D --W $((W-1)) --tl 1200
done
