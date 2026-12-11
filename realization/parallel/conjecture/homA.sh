# Deletion continuation. Usage: bash homA.sh p target_widths NS K0 K1 outdir
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
GBS_NS=$3 $J hsearch.jl $1 $2 $4 $5 $6 1
echo ALLDONE
