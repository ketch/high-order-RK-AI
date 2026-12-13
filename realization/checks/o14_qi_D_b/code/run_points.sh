#!/bin/bash
# usage: run_points.sh P  -- all finite-set specs, branch-2 test modulo P (one core)
cd ~/rk_o14_qi_D_b
for s in exc_chart4_F2 exc_chart4_F4 exc_chart5_F2 exc_chart5_F4 exc_chart6_F2 exc_chart6_F4 exc_chart7_F2 exc_chart7_F4 \
         exc_chart8_F2 exc_chart8_F4 exc_chart9_F2 exc_chart9_F4 lamfac_ex4_F2_p1 lamfac_ex5_F2_p1 lamfac_ex6_F2_p1 \
         lamfac_ex7_F2_p1 pts_chart0_F2 pts_chart1_F4_extra pts_chart2_F4 pts_chart2_F4_extra pts_chart3_F2 pts_chart3_F4; do
  echo "=== $s"
  ~/.juliaup/bin/julia --project=env points2.jl team_b/specs/$s.json $1
done
