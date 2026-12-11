# Newton test on the classical order-9, 2-processor near misses and float64 successes of round 1 (~/rk_parallel/p9)
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for f in ../rk_parallel/p9/sol_* $(ls ../rk_parallel/p9/near_* | head -12); do echo "== $f"; $J newton64.jl 9 2,2,2,2,2,2,2,2 $f 25; done
echo ALLDONE
