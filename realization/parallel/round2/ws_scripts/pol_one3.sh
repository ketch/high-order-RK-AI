# BigFloat polish (256 bits) of linear order-9 depth-9 solutions with one level of width 3 (18 stages) that pass the Newton screen; linear tester
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
$J polish.jl 9 2,2,2,2,3,2,2,2 lin9one3/sol_p9_lin_w22223222_geo_nodes_b0_seed1_k15.txt pol/s18_p9lin_d9_w22223222_k15.txt 256 30
$J polish.jl 9 3,2,2,2,2,2,2,2 lin9one3/sol_p9_lin_w32222222_geo_nodes_b0_seed1_k23.txt pol/s18_p9lin_d9_w32222222_k23.txt 256 30
for f in pol/s18_p9lin_*; do echo "== $f"; for seed in 1 2; do python3 checks/tools/linear_series.py $f 18 9 $seed | tail -3; done; python3 checks/tools/forest_random.py $f 18 9 1 100 | tail -1; done
echo ALLDONE
