# Conjecture test P(p) = ceil(p/4): linear order 11 at depth 11 on 3 processors (31 stages); 30 starts, then Newton screen
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
$J psearch.jl 11 3,3,3,3,3,3,3,3,3,3 0 20 4000 lin11w3 geo 0 nodes 1
for f in $(ls lin11w3/sol_* 2>/dev/null); do echo "== $f"; $J newton64.jl 11 3,3,3,3,3,3,3,3,3,3 $f 3; done
echo ALLDONE
