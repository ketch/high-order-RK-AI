#!/bin/bash
cd ~/rk_o14_qi_D_b
J="$HOME/.juliaup/bin/julia --project=env pencil2.jl"
$J team_b/specs/pen_chart2_F2.json 1
$J team_b/specs/pts_chart3_F2.json 1
$J team_b/specs/pts_chart3_F2.json 3
$J team_b/specs/pts_chart3_F2.json 2
