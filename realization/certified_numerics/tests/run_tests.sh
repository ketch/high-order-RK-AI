#!/bin/bash
# run on the workstation in ~/rk_certnum/tests
SING=~/rk_proofcheck/sing/bin/Singular
JL="~/.juliaup/bin/julia --project=~/rk_certnum/env"
for t in t1 t2 t4 t5 t6; do
  echo "=================== $t"; cat $t.sys
  for p in 3 7 1073741789; do python3 ../scripts/degmodp.py $t.sys $p ${t}_$p.sing && $SING -q ${t}_$p.sing; done
  $JL ../scripts/solve_cert.jl $t.sys $t total
done
echo "=================== t3"; $SING -q t3_sat.sing
