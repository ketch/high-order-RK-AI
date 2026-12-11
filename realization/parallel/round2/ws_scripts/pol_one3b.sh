# BigFloat polish (256 bits) of the best-screened linear order-9 width-3 solutions (level 4 of width 3); linear testers
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
for k in 40 20; do $J polish.jl 9 2,2,2,3,2,2,2,2 lin9one3/sol_p9_lin_w22232222_geo_nodes_b0_seed1_k$k.txt pol/s18_p9lin_d9_w22232222_k$k.txt 256 20; done
for f in $(ls pol/s18_p9lin_d9_w22232222_* 2>/dev/null); do echo "== $f"; for seed in 1 2; do python3 checks/tools/linear_series.py $f 18 9 $seed | tail -3; done; python3 checks/tools/forest_random.py $f 18 9 1 100 | tail -1; done
echo ALLDONE
