#!/bin/bash
# job_g2.sh CORE S SCEN...  tables N(2,h), h <= S-2, with bud_count_g2 (12 GB cap); output tabs/G2_SCEN_S.txt
cd ~/rk_checks/pair_bound_b/R/realization/checks/pair_bound_b || exit 1
CORE=$1; S=$2; shift 2
ulimit -v 12000000
for sc in "$@"; do
  /usr/bin/time -f "%e s %M KB" taskset -c $CORE ./bud_count_g2 $sc $S 2 > tabs/G2_${sc}_${S}.txt 2> logs/G2_${sc}_${S}.log || echo "table $sc failed" >> logs/G2_${sc}_${S}.log
done
echo done
