#!/bin/bash
# job_nr.sh CORE S SCEN...  (workstation; one core; 12 GB virtual-memory cap)
# Tables N_R(g,h) for g + h <= S with check B of block_count's own count (bud_count.cpp), to test the author's formula
# N_R = min(N_gen, N_0 + R) for budgets R not computed before.  Output: tabs/T_SCEN_S.txt, logs/T_SCEN_S.log (time, peak memory).
cd ~/rk_checks/pair_bound_b/R/realization/checks/pair_bound_b || exit 1
CORE=$1; S=$2; shift 2
ulimit -v 12000000
mkdir -p tabs logs
for sc in "$@"; do
  /usr/bin/time -f "%e s %M KB" taskset -c $CORE ../block_count_b/bud_count $sc $S > tabs/T_${sc}_${S}.txt 2> logs/T_${sc}_${S}.log || echo "table $sc failed" >> logs/T_${sc}_${S}.log
done
echo done
