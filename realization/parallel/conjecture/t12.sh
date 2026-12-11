# Target: linear order 12, depth 12, 3 processors (34 stages), GBS starts of order 10 (5 sequences) + extras.
# Usage: bash t12.sh NS SIGPERT K0 K1 [SEED]
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
GBS_NS=$1 SIG_PERT=$2 ALG=${ALG:-ns} $J lsearch.jl 12 3,3,3,3,3,3,3,3,3,3,3 gbs $3 $4 3000 t12 ${5:-1}
echo ALLDONE
