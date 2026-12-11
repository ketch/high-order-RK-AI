#!/bin/bash
# usage: pol.sh p widths file...   polish each file (all conditions), output to file.pol
p=$1; w=$2; shift 2
for f in "$@"; do ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns polish_cf.jl $p $w $f 25 256 > $f.pol 2>&1; done
