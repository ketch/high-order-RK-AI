# Calibration A: linear order 8, depth 8, 2 processors (15 stages): random "nodes" starts vs GBS starts (order 6 + extras)
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
W=2,2,2,2,2,2,2
$J lsearch.jl 8 $W nodes 0 60 4000 calA 1
for ns in 2,4,6 2,4,8 2,6,8; do for q in 0.01 0.1; do
  GBS_NS=$ns SIG_PERT=$q $J lsearch.jl 8 $W gbs 0 60 4000 calA 1
done; done
echo ALLDONE
