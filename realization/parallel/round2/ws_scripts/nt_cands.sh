# Newton test (newton64.jl) on float64 successes of round 1: order 9 on 3 processors (25 stages), order 8 with 11 and 12 stages
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for f in ../rk_parallel/p9w3/sol_*; do echo "== $f"; $J newton64.jl 9 3,3,3,3,3,3,3,3 $f 6; done
for f in ../rk_parallel/p8s11/sol_* ../rk_parallel/p8s12/sol_*; do
  w=$(basename $f | sed -E "s/.*_w([0-9]+)_.*/\1/" | sed -E "s/(.)/\1,/g; s/,$//")
  echo "== $f widths $w"; $J newton64.jl 8 $w $f 6; done
echo ALLDONE
