#!/bin/bash
# chainA.sh I SECONDS: linear solutions out/gI.txt -> refined (out/cI.txt) -> constants (out/kI.txt) -> tree equations, SECONDS for each linear solution (out/zI.txt)
i=$1; J="$HOME/.juliaup/bin/julia -t1 --heap-size-hint=1G --project=$HOME/rk_julia/jlenv_ns"
$J conv35g.jl out/g$i.txt out/c$i.txt > out/c$i.log 2>&1 && $J export35.jl out/c$i.txt out/k$i.txt > out/k$i.log 2>&1 && ./grid35 out/k$i.txt 0 $i $2 out/z$i.txt
