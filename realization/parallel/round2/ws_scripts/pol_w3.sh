# BigFloat polishing (polish.jl, 256 bits) of the order-9, 3-processor float64 solutions that passed the float64 Newton test
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for k in 120 12 10 135 162; do echo "== k$k $(date +%T)"; $J polish.jl 9 3,3,3,3,3,3,3,3 ../rk_parallel/p9w3/sol_p9_w33333333_geo_nodes_b30_seed1_k$k.txt pol/s25_p9_d9_w33333333_k$k.txt 256 25; done
echo ALLDONE
