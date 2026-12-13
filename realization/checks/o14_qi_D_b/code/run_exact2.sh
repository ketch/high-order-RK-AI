#!/bin/bash
cd ~/rk_o14_qi_D_b
J="$HOME/.juliaup/bin/julia --project=env exactsets.jl"
echo "=== exc_chart6_F2"; $J team_b/specs/exc_chart6_F2.json 1 3 4
echo "=== exc_chart7_F2"; $J team_b/specs/exc_chart7_F2.json 1 3 4
echo "=== exc_chart8_F2"; $J team_b/specs/exc_chart8_F2.json 1 3
echo "=== exc_chart9_F2"; $J team_b/specs/exc_chart9_F2.json 1 3 4
echo "=== exc_chart9_F4"; $J team_b/specs/exc_chart9_F4.json 1
