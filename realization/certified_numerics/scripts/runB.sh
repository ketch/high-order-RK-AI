#!/bin/bash
# calibration: kind B (order 16 with 30), branches 1 and 2 of order16_30b/NOTES.md Section 4
JL="~/.juliaup/bin/julia --project=~/rk_certnum/env"
PY=~/rk_o14branches/venv/bin/python
SING=~/rk_proofcheck/sing/bin/Singular
cd ~/rk_certnum/calib
for br in br1 br2; do
  echo "######## kind B $br"
  $PY ../scripts/degmulti.py kindB_$br.sys 536870909 kB_$br.sing && $SING -q kB_$br.sing
  $PY ../scripts/degmulti.py kindB_$br.sys 1073741789 kB_${br}_2.sing && $SING -q kB_${br}_2.sing | tail -1
  /usr/bin/time -f "wall %e s, peak %M kB" $JL ../scripts/solve_cert.jl kindB_$br.sys cB_$br polyhedral
done
