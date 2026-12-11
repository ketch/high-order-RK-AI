# Newton screen of all linear order-9 float64 successes with one width-3 level (18 stages); waits for the searches to end
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
export TABSUFFIX=_lin
while ! (grep -q ALLDONE logs/run_lin9one3a.out && grep -q ALLDONE logs/run_lin9one3b.out); do sleep 20; done
for f in lin9one3/sol_*; do w=$(basename $f | sed -E "s/.*_w([0-9]+)_.*/\1/" | sed -E "s/(.)/\1,/g; s/,$//"); echo "== $f"; $J newton64.jl 9 $w $f 3; done
echo ALLDONE
