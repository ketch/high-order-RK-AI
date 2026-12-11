#!/bin/bash
# controls for checker A of explicit32_115; usage: controls.sh METHODTAG CORE
# small parameters: all trees through order 12, 20 random trees per order 13-24, 40 per order 25-33, seed 7
M=$1; C=$2
run() { taskset -c $C venv/bin/python chk115.py erk32_115_Z32s_${M}.txt 12 20 40 7 "$@"; }
run          > ctl_${M}_base.log 2>&1
run a,80,40,1e-30 > ctl_${M}_a80_40.log 2>&1
run b,100,1e-30   > ctl_${M}_b100.log 2>&1
run round,100     > ctl_${M}_round100.log 2>&1
run round,90      > ctl_${M}_round90.log 2>&1
echo finished > ctl_${M}.done
