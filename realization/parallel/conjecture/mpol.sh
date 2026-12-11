# Extended-precision polish of a list of points: bash mpol.sh p widths outdir file1 [file2 ...]
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_par_conj/jlenv_mf"
p=$1; w=$2; od=$3; shift 3; mkdir -p $od
for f in "$@"; do echo "== $f"; $J mpolish.jl $p $w $f $od/$(basename $f .txt)_mpol.txt 60; done
echo ALLDONE
