#!/bin/bash
# run Newton-group centres sequentially on one core: lanes2.sh CPU JOBFILE
# job line: key kspec xspec truncn tprec delta [atrunc] [skipdeg]
cpu=$1; jobs=$2
cd ~/rk_o14_iib_special_second
while read -r key kspec xspec trunc tprec delta atrunc skipdeg; do
  [ -z "$key" ] && continue
  ATRUNC=${atrunc:-0} SKIPDEG=${skipdeg:-1000} TRUNCN=$trunc TPREC=$tprec DELTA=$delta taskset -c $cpu ~/.juliaup/bin/julia --project=env code/newton.jl data/C.txt Xmajor $key $kspec $xspec > logs/newton/$key.log 2>&1
done < $jobs
