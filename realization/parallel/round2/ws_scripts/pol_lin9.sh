# BigFloat polishing (256 bits) of the linear order-9 float64 successes on 2 processors (and one profile with a width-3 level)
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
echo "== k62 $(date +%T)"; $J polish.jl 9 2,2,2,2,2,2,2,2 lin9/sol_p9_lin_w22222222_geo_nodes_b0_seed1_k62.txt pol/s17_p9lin_d9_w22222222_k62.txt 256 30
echo "== one3 k17 $(date +%T)"; $J polish.jl 9 3,2,2,2,2,2,2,2 lin9one3/sol_p9_lin_w32222222_geo_nodes_b0_seed1_k17.txt pol/s18_p9lin_d9_w32222222_k17.txt 256 30
echo ALLDONE
