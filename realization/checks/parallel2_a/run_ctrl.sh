#!/bin/bash
# workstation ~/rk_chk_par_a/chk: rerun of the author's Newton screen (newton64.jl) and BigFloat polish (polish.jl)
# on (a) the control "linear order 9, depth 10, 2 processors" (11 float64 successes in ~/rk_parallel2/lin9d10, never
# screened by the author), and (b) the depth-9 two-processor successes (linear k62, k97, k131; classical k1016, k2303).
# Polished control tableaux are written to ctrl/ and then checked with own_check2.py (caterpillar residuals).
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TRIJAC=$HOME/rk_parallel2/trijac_kernel.jl TABDIR=$HOME/rk_parallel2/tables
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"; S=$HOME/rk_parallel2
mkdir -p ctrl
echo "### (b) depth 9, 2 processors"
for f in $S/lin9/sol_*; do echo "== $f"; TABSUFFIX=_lin $J $S/newton64.jl 9 2,2,2,2,2,2,2,2 $f 4; done
for f in $HOME/rk_parallel/p9/sol_*; do echo "== $f"; $J $S/newton64.jl 9 2,2,2,2,2,2,2,2 $f 4; done
echo "### (a) control: depth 10, 2 processors, linear order 9"
for f in $S/lin9d10/sol_*; do
  k=$(basename $f .txt | sed -E 's/.*_k//'); echo "== $f $(date +%T)"
  TABSUFFIX=_lin $J $S/newton64.jl 9 2,2,2,2,2,2,2,2,2 $f 4
  TABSUFFIX=_lin $J $S/polish.jl 9 2,2,2,2,2,2,2,2,2 $f ctrl/s19_p9lin_d10_k$k.txt 256 15 2>&1 | grep -vE "^Stacktrace|^ \[|^   @|^in expression"
done
echo ALLDONE
