# Linear order 8 at depth 8 on 2 processors with 11 stages (round-1 float64 solutions): Newton screen and BigFloat polish
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
for f in ../rk_parallel/lin8s11/sol_*; do w=$(basename $f | sed -E "s/.*_w([0-9]+)_.*/\1/" | sed -E "s/(.)/\1,/g; s/,$//"); echo "== $f $w"; $J newton64.jl 8 $w $f 3; done
$J polish.jl 8 2,1,1,2,1,2,1 ../rk_parallel/lin8s11/sol_p8_lin_w2112121_geo_nodes_b0_seed1_k42.txt pol/s11_p8lin_d8_w2112121_k42.txt 320 30
$J polish.jl 8 2,1,2,2,1,1,1 ../rk_parallel/lin8s11/sol_p8_lin_w2122111_geo_nodes_b0_seed1_k51.txt pol/s11_p8lin_d8_w2122111_k51.txt 320 30
echo ALLDONE
