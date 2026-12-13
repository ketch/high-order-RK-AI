#!/bin/bash
# usage: runcurves.sh PRIME spec1 spec2 ...  (run on one core, sequentially)
cd ~/rk_a2_endcharts_b
P=$1; shift
for s in "$@"; do
  n=$(basename $s .json)
  /usr/bin/time -v ~/.juliaup/bin/julia --project=env jl/curve_run.jl specs/$n.json $P > runs/${n}_p$P.log 2> runs/${n}_p$P.time
done
