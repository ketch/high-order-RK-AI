# Positive control for order 12 on 3 processors: depth 13 (widths 3^12, 37 stages; GBS order 12 fits, so methods exist),
# GBS starts of order 10 (5 sequences) + extras. Usage: bash ctl13.sh NS SIGPERT K0 K1
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
GBS_NS=$1 SIG_PERT=$2 ALG=${ALG:-ns} $J lsearch.jl 12 3,3,3,3,3,3,3,3,3,3,3,3 gbs $3 $4 3000 ctl13 1
echo ALLDONE
