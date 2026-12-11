#!/bin/bash
# run_ode.sh TAG: ODE tests (problems L, R, K) at 600 and 900 bits with stored coefficients, and at 600 bits with coefficients rounded to 100 and 90 digits
cd ~/rk_chk33_b; T=$1; F=methods/erk33_122_$T.txt; md5sum $F ode33.py
for cfg in "600 0" "900 0" "600 100" "600 90"; do set -- $cfg
  L=logs/ode_${T}_p$1_r$2
  /usr/bin/time -v python3 -B ode33.py $F 122 $1 $2 L,R,K > $L.log 2> $L.time
done; echo done
