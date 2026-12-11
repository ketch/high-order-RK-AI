# Polish every sol_* file of a search directory and summarize (regular = polished below 10^(-0.8*77)).
# Usage: bash polbatch.sh p widths dir pattern outdir   (summary: outdir/summary_<pattern>.txt)
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
p=$1; w=$2; d=$3; pat=$4; od=$5; mkdir -p $od
sum=$od/summary_$(echo $pat | tr -c 'A-Za-z0-9_.-' '_').txt; : > $sum
for f in $d/sol_*${pat}*; do
  o=$od/$(basename $f .txt)_pol.txt
  if $J lpolish.jl $p $w $f $o 256 20 > $od/$(basename $f .txt).log 2>&1; then echo "$(basename $f) REGULAR" >> $sum; else echo "$(basename $f) fail" >> $sum; fi
done
echo ALLDONE
