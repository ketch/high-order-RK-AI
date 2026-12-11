# Prefix problems (PREFIX_LEMMA.md), linear: levels 0..q-1 on 2 processors (widths 2^(q-1)), weight omega_a,
# order q; feasible for every q <= p if a 2-processor depth-p method of linear order p exists (a = p - q).
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin NEARSAVE=1e-8
for qa in "5 0" "5 1" "5 2" "5 3" "5 4" "5 5" "5 6" "6 0" "6 1" "6 2" "6 3" "6 4" "6 5" "7 0" "7 1" "7 2" "7 3" "7 4" "8 0" "8 1" "8 2" "8 3"; do
  set -- $qa; q=$1; a=$2; w=$(printf "2,%.0s" $(seq 1 $((q-1))) | sed "s/,$//")
  WEIGHT_A=$a $J psearch_w.jl $q $w 0 40 3000 pre geo 0 nodes 1
done
echo ALLDONE
