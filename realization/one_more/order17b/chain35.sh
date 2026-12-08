#!/bin/bash
# chain35.sh INDEX (0, 1, 2): one job after the other on one core: more linear solutions for 35 stages, curves through all solutions found so far (every third one), planted tree equations, real tree equations
i=$1; J="$HOME/.juliaup/bin/julia -t1 --heap-size-hint=1G --project=$HOME/rk_julia/jlenv_ns"
$J lin35.jl $((200+i)) 900 out/kk$i.txt > out/kk$i.log 2>&1
cat out/k[0-9].txt out/k1[0-9].txt out/kk*.txt | awk -v i=$i 'NR%3==i' > out/LL$i.txt
timeout 1200 $J cont35.jl out/LL$i.txt out/CC$i.txt 50 > out/cc$i.log 2>&1
$J nl35.jl out/CC$i.txt $((300+i)) 900 out/pp$i.txt 1 > out/pp$i.log 2>&1
$J nl35.jl out/CC$i.txt $((400+i)) 3000 out/rr$i.txt 0 > out/rr$i.log 2>&1
