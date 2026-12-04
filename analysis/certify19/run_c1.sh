#!/bin/bash
# C1: structured refinement of the 9 stored lob19 methods, one per physical core (CPUs 48-56, assigned to the
# certifier 2026-12-04), 6 GB resident cap each. Run on the workstation in ~/rk_cert19. PIDs in c1/pids.txt.
cd ~/rk_cert19 || exit 1
mkdir -p c1
: > c1/pids.txt
cpu=48
for k in 7050 13786 15557 15570 5369 5603 7947 8941 2909; do
  f=in/s19_p11_nsgeo_lob19_k$k.txt
  nohup setsid systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=0 \
    taskset -c $cpu venv/bin/python -u refine_struct.py $f c1/lob19_k${k}_struct110.txt \
    --dps 110 --mode full --tol 1e-8 --thr 60 --steps 8 > c1/k$k.log 2>&1 < /dev/null &
  echo "k$k cpu $cpu pid $!" >> c1/pids.txt
  cpu=$((cpu + 1))
done
