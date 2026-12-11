#!/bin/bash
# workstation ~/rk_chk_par_a/chk: BigFloat polish (author's polish.jl, 256 bits) of the control "linear order 9, depth 9,
# 3 processors" float64 successes (~/rk_parallel2/lin9w3; screened by the author, never polished); waits for run_ctrl.sh.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TRIJAC=$HOME/rk_parallel2/trijac_kernel.jl TABDIR=$HOME/rk_parallel2/tables
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; S=$HOME/rk_parallel2
while kill -0 $(cat ctrl.pid) 2>/dev/null; do sleep 10; done
mkdir -p ctrl
for f in $S/lin9w3/sol_*; do
  k=$(basename $f .txt | sed -E 's/.*_k//'); echo "== $f $(date +%T)"
  TABSUFFIX=_lin $J $S/polish.jl 9 3,3,3,3,3,3,3,3 $f ctrl/s25_p9lin_d9_w3_k$k.txt 256 15 2>&1 | grep -vE "^Stacktrace|^ \[|^   @|^in expression"
done
echo ALLDONE
