#!/bin/bash
# Structured refinement (C1-style) of the 7 stored (11,18) methods at 110 digits, one per physical core
# (CPUs 30-36 of the certifier18's 30-39), 6 GB resident cap each. Run on the workstation in ~/rk_cert18.
cd ~/rk_cert18 || exit 1
: > c1/pids.txt
cpu=30
for f in in/s18_p11_*.txt; do
  k=$(basename "$f" .txt | sed 's/s18_p11_nsgeo_//')
  o7=4; case $k in *o123333*) o7=3;; esac
  nohup setsid systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=0 \
    taskset -c $cpu ~/rk_cert19/venv/bin/python -u refine_struct18.py "$f" c1/${k}_struct110.txt \
    --dps 110 --mode full --tol 1e-8 --thr 60 --steps 8 --o7 $o7 > c1/$k.log 2>&1 < /dev/null &
  echo "$k cpu $cpu pid $!" >> c1/pids.txt
  cpu=$((cpu + 1))
done
