# Classical order 9, depth 9: widths 2 except one level of width 3 (18 stages); 30 starts each; then the Newton screen
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for w in 2,2,2,2,3,2,2,2 2,2,2,2,2,3,2,2 2,2,2,2,2,2,3,2 2,2,2,2,2,2,2,3; do NEARSAVE=0 $J psearch.jl 9 $w 0 30 4000 p9one3 geo 0 nodes 1
  for f in $(ls p9one3/sol_p9_w$(echo $w | tr -d ,)_* 2>/dev/null); do echo "== $f"; $J newton64.jl 9 $w $f 3; done
done
echo ALLDONE
