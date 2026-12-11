# Control for order 12 at depth 12: widths 4,4,4,3,...,3 (37 stages; GBS(2..12) fits, so methods exist), GBS order-10
# starts + extras (the same start family as t12.sh with three more slots). Usage: bash ctl4.sh NS SIGPERT K0 K1
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
GBS_NS=$1 SIG_PERT=$2 ALG=${ALG:-ns} $J lsearch.jl 12 4,4,4,3,3,3,3,3,3,3,3 gbs $3 $4 3000 ctl4 1
echo ALLDONE
