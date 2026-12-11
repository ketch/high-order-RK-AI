#!/bin/bash
# checker A of growth_measure: beam3.py (row model, repeated nodes, pair moves) reruns, k = 4..10, realizations
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"  # the work folder, with orig/ (copy of growth_measure) and mine/ (these scripts)
O=$PWD/orig
mkdir -p out
for k in 4 5 6 7 8 9 10; do for B in 20 60; do for lam in 0.5 1.0 2.0; do
  case "$B/$lam" in 20/0.5) a=25;; 20/1.0) a=30;; 20/2.0) a=40;; 60/0.5) a=65;; 60/1.0) a=70;; 60/2.0) a=80;; esac
  s=$((k*1000+a)); t=r_k${k}_B${B}_l${lam}
  python3 -B mine/rec_beam3.py $O out/$t.json $k $B $s $lam 3 1 0 $((k-1)) out/their_$t.json > out/$t.log 2>&1
  python3 -B mine/realize.py out/$t.json >> out/realize_r.log 2>&1
done; done; done
echo DONE >> out/realize_r.log
