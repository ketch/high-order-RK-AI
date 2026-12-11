# Calibration B (positive control, existence known by GBS order 10): linear order 10, depth 10, 3 processors
# (28 stages), GBS starts of order 8 (4 sequences) + extras. Usage: bash calB.sh NS SIGPERT K1
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
GBS_NS=$1 SIG_PERT=$2 $J lsearch.jl 10 3,3,3,3,3,3,3,3,3 gbs 0 $3 3000 calB 1
echo ALLDONE
