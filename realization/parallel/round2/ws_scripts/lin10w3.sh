# Conjecture test P(p) = ceil(p/4): linear order 10 at depth 10 on 3 processors (28 stages); 30 starts, then Newton screen
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
$J psearch.jl 10 3,3,3,3,3,3,3,3,3 0 30 4000 lin10w3 geo 0 nodes 1
for f in $(ls lin10w3/sol_* 2>/dev/null); do echo "== $f"; $J newton64.jl 10 3,3,3,3,3,3,3,3,3 $f 3; done
echo ALLDONE
