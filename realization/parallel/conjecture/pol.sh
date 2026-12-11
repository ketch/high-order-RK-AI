# Polish float64 points in BigFloat: bash pol.sh p widths outdir file1 [file2 ...]
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
p=$1; w=$2; od=$3; shift 3; mkdir -p $od
for f in "$@"; do echo "== $f"; $J lpolish.jl $p $w $f $od/$(basename $f .txt)_pol.txt 256 60; done
echo ALLDONE
