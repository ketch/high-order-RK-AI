#!/bin/bash
# checker A of growth_measure: generic beam (beam.py) reruns, k = 4..12, realizations, negative controls, W test
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"  # the work folder, with orig/ (copy of growth_measure) and mine/ (these scripts)
O=$PWD/orig
mkdir -p out
for k in 4 5 6 7 8 9 10; do for B in 10 40; do for lam in 0.5 1.0 2.0; do
  s=$((k*100+B)); t=g_k${k}_B${B}_l${lam}
  python3 -B mine/rec_beam.py $O out/$t.json $k $B $s $lam 100000 out/their_$t.json > out/$t.log 2>&1
  python3 -B mine/realize.py out/$t.json >> out/realize_g.log 2>&1
done; done; done
for k in 11 12; do t=g_k${k}_B10_l1.0; s=$((k*100+10))
  python3 -B mine/rec_beam.py $O out/$t.json $k 10 $s 1.0 100000 out/their_$t.json > out/$t.log 2>&1
  python3 -B mine/realize.py out/$t.json >> out/realize_g.log 2>&1
done
for t in g_k7_B10_l1.0 g_k10_B10_l2.0; do
  python3 -B mine/neg.py out/$t.json out/neg_$t >> out/neg.log 2>&1
  python3 -B mine/realize.py out/neg_${t}_nu.json >> out/neg.log 2>&1
  python3 -B mine/realize.py out/neg_${t}_x.json >> out/neg.log 2>&1
done
python3 -B mine/wtest.py $O 10 40 7 out/g_k10_B10_l0.5.json out/g_k10_B10_l2.0.json out/g_k10_B40_l1.0.json > out/wtest.log 2>&1
echo DONE >> out/realize_g.log
