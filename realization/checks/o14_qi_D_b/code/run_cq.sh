#!/bin/bash
cd ~/rk_o14_qi_D_b
P=$(sed -n "$1,$2p" primes61.txt | tr "\n" " ")
exec ~/.juliaup/bin/julia --project=env cqmod.jl $P
