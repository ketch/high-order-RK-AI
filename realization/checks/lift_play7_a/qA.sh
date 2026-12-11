#!/bin/bash
# checker A, queue A (core 46): independent verifier verify_rows.py on all plays, negative controls, then author's verify_quad s1
ulimit -v 6000000
cd ~/rk_chk_lift_a/mine
PY=~/rk_gamesearch/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for k in k7 k8; do /usr/bin/time -v $PY verify_rows.py ../orig/play_best.json $k > rows_best_$k.log 2>&1; done
for s in 3 1 4; do
  f=../orig/play10_s3.json; [ $s != 3 ] && f=play10_s$s.json
  for k in k10 k9; do /usr/bin/time -v $PY verify_rows.py $f $k > rows_s${s}_$k.log 2>&1; done
done
$PY verify_rows.py ../orig/play_best.json k7 node:10 > neg_k7_node10.log 2>&1
$PY verify_rows.py ../orig/play_best.json k7 nu:12 > neg_k7_nu12.log 2>&1
$PY verify_rows.py ../orig/play_best.json k8 node:12 > neg_k8_node12.log 2>&1
$PY verify_rows.py ../orig/play10_s3.json k10 node:19 > neg_k10_node19.log 2>&1
$PY verify_rows.py ../orig/play10_s3.json k10 nu:21 > neg_k10_nu21.log 2>&1
cd ~/rk_chk_lift_a/run
for k in k10 k9; do /usr/bin/time -v $PY verify_quad.py ../mine/play10_s1.json $k > vq_s1_$k.log 2>&1; done
echo DONE_A > ~/rk_chk_lift_a/doneA
