#!/bin/bash
cd ~/rk_o14_qi_D_b
for s in exc_chart4_F2 exc_chart4_F4 exc_chart5_F2 exc_chart5_F4 exc_chart6_F2 exc_chart6_F4 exc_chart7_F2 exc_chart7_F4 \
         exc_chart8_F2 exc_chart8_F4 exc_chart9_F2 exc_chart9_F4; do
  echo "=== $s"
  ~/.juliaup/bin/julia --project=env exactsets.jl team_b/specs/$s.json
done
