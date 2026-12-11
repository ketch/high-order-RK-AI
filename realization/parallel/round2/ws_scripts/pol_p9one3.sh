# BigFloat polish (256 bits) of the classical order-9, depth-9, 18-stage solution with one level of width 3 (level 5) that passed the Newton screen; then both testers
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
$J polish.jl 9 2,2,2,2,3,2,2,2 p9one3/sol_p9_w22223222_geo_nodes_b0_seed1_k5.txt pol/s18_p9_d9_w22223222_k5.txt 256 25 && python3 par/check_method.py pol/s18_p9_d9_w22223222_k5.txt
echo ALLDONE
