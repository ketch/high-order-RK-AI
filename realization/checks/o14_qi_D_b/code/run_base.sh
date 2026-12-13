#!/bin/bash
cd ~/rk_o14_qi_D_b
J="$HOME/.juliaup/bin/julia --project=env"
for s in pt_chart1_half pt_chart3_cubic_half pt_chart3_cubic_x2; do $J ptexact.jl team_b2/specs/$s.json; done
for i in 1 2 3; do $J basepts2.jl team_b2/specs/basepts_chart$i.json; done
