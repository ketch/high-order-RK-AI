# Control: linear order 9 at depth 9 on 3 processors (25 stages); then the Newton test on the saved end points
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
TABSUFFIX=_lin NEARSAVE=1e-6 $J psearch.jl 9 3,3,3,3,3,3,3,3 0 40 4000 lin9w3 geo 0 nodes 1
for f in lin9w3/sol_* $(ls lin9w3/near_* | head -8); do echo "== $f"; TABSUFFIX=_lin $J newton64.jl 9 3,3,3,3,3,3,3,3 $f 25; done
echo ALLDONE
