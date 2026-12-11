# Which level needs a third processor? Linear order 9, depth 9, widths 2 except one level of width 3 (18 stages); 50 starts each
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for w in 3,2,2,2,2,2,2,2 2,3,2,2,2,2,2,2 2,2,3,2,2,2,2,2 2,2,2,3,2,2,2,2; do TABSUFFIX=_lin NEARSAVE=1e-8 $J psearch.jl 9 $w 0 50 4000 lin9one3 geo 0 nodes 1; done
echo ALLDONE
