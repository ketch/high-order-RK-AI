J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for f in lin9/near_*; do echo "== $f"; TABSUFFIX=_lin $J newton64.jl 9 2,2,2,2,2,2,2,2 $f 25; done
echo ALLDONE
