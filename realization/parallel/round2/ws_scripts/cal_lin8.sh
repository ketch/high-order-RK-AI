# Calibration of newton64.jl: linear order 8 on 2 processors (15 stages, solutions known to exist): search 60 starts,
# then run the Newton test on every saved end point (successes and near misses).
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
TABSUFFIX=_lin NEARSAVE=1e-6 $J psearch.jl 8 2,2,2,2,2,2,2 0 60 3000 cal8 geo 0 nodes 1
for f in cal8/near_* cal8/sol_*; do echo "== $f"; TABSUFFIX=_lin $J newton64.jl 8 2,2,2,2,2,2,2 $f 25; done
echo ALLDONE
