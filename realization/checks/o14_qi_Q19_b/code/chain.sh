#!/bin/bash
# run several bases one after the other: chain.sh TAG BASE1 BASE2 ...
tag=$1; shift
for b in "$@"; do
  name=$(echo "$b" | tr -c 'A-Za-z0-9\n' '_' | cut -c1-20)
  echo "=== base $b" 
  ~/.juliaup/bin/julia --project=env run_base.jl regular_polys.txt "$b" 300 300 > logs/v2_${name}.log 2>&1
  grep RESULT logs/v2_${name}.log
done
