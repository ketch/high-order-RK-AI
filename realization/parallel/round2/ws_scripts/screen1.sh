# Newton screen (newton64.jl, 3 steps) on: linear order-9 float64 successes on 2 processors and with one width-3 level,
# and the prefix problems q = 8, a = 1..3 (linear, 2 processors)
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
for f in lin9/sol_* lin9one3/sol_*; do w=$(basename $f | sed -E "s/.*_w([0-9]+)_.*/\1/" | sed -E "s/(.)/\1,/g; s/,$//"); echo "== $f"; $J newton64.jl 9 $w $f 3; done
echo ALLDONE
for a in 1 2 3; do for f in $(ls pre/sol_p8_lin_a${a}_* 2>/dev/null); do echo "== $f"; WEIGHT_A=$a $J newton64.jl 8 2,2,2,2,2,2,2 $f 3; done; done
for f in $(ls pre/sol_p8_lin_a0_* | head -4); do echo "== $f (control, a=0)"; WEIGHT_A=0 $J newton64.jl 8 2,2,2,2,2,2,2 $f 3; done
echo ALLDONE2
