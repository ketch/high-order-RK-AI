# BigFloat polishing (320 bits) of order-8 depth-8 float64 solutions with 11 stages (one level of width 3) and 12 stages (2 processors)
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
R=../rk_parallel
$J polish.jl 8 1,1,1,2,1,3,1 $R/p8s11/sol_p8_w1112131_geo_nodes_b0_seed1_k104.txt pol/s11_p8_d8_w1112131_k104.txt 320 30
$J polish.jl 8 1,1,1,2,1,3,1 $R/p8s11/sol_p8_w1112131_geo_nodes_b0_seed1_k42.txt pol/s11_p8_d8_w1112131_k42.txt 320 30
$J polish.jl 8 2,1,1,1,1,3,1 $R/p8s11/sol_p8_w2111131_geo_nodes_b0_seed1_k8.txt pol/s11_p8_d8_w2111131_k8.txt 320 30
$J polish.jl 8 2,1,1,2,2,2,1 $R/p8s12/sol_p8_w2112221_geo_nodes_b0_seed1_k47.txt pol/s12_p8_d8_w2112221_k47.txt 320 30
$J polish.jl 8 2,1,2,2,2,1,1 $R/p8s12/sol_p8_w2122211_geo_nodes_b0_seed1_k7.txt pol/s12_p8_d8_w2122211_k7.txt 320 30
$J polish.jl 8 2,1,2,2,1,2,1 $R/p8s12/sol_p8_w2122121_geo_nodes_b0_seed1_k85.txt pol/s12_p8_d8_w2122121_k85.txt 320 30
$J polish.jl 8 1,1,2,2,2,2,1 $R/p8s12/sol_p8_w1122221_geo_nodes_b0_seed1_k27.txt pol/s12_p8_d8_w1122221_k27.txt 320 30
for f in pol/s11_p8_* pol/s12_p8_*; do python3 par/check_method.py $f; done
echo ALLDONE
