#!/bin/bash
# run_tables.sh CORE S SCEN...   (workstation; one core, 16 GB cap; tables T_SCEN_S.txt, logs in logs/)
cd ~/rk_cdiag_b || exit 1
CORE=$1; S=$2; shift 2
ulimit -v 16000000
for sc in "$@"; do
  /usr/bin/time -v taskset -c $CORE ./own_count $sc $S > T_${sc}_${S}.txt 2> logs/T_${sc}_${S}.log
done
