#!/bin/bash
# calibration: kind A (order 16 with 30, special ends), states I alpha (affine chart) and II alpha (chart u -> 1/u)
JL="~/.juliaup/bin/julia --project=~/rk_certnum/env"
cd ~/rk_certnum/calib
/usr/bin/time -v $JL ../scripts/solve_cert.jl kindA2_Ia.sys cA_Ia polyhedral 2>&1 | grep -v "^\s*\(Page\|File\|Socket\|Signals\|Swaps\|Volun\|Invol\|Average\|Exit\|Minor\|Major\|Percent\)"
/usr/bin/time -v $JL ../scripts/solve_cert.jl kindA2_IIa.sys cA_IIa polyhedral u 2>&1 | grep -v "^\s*\(Page\|File\|Socket\|Signals\|Swaps\|Volun\|Invol\|Average\|Exit\|Minor\|Major\|Percent\)"
/usr/bin/time -v $JL ../scripts/solve_cert.jl kindA2_IIa.sys cA_IIa_aff polyhedral 2>&1 | grep -v "^\s*\(Page\|File\|Socket\|Signals\|Swaps\|Volun\|Invol\|Average\|Exit\|Minor\|Major\|Percent\)"
