#!/bin/bash
# sos_batch2.sh: second round of Idea B tests (larger trace bound, higher degree)
cd ~/rk_realcert; PY=venv/bin/python
$PY sos_test.py quad1 1
for W in "2,-1,-1,1" "3,-3,2,-1"; do
  for T in 1000 100000; do for d in 2 3 4; do echo "=== WEIGHTS=$W TRACE=$T d=$d"; WEIGHTS=$W TRACE=$T timeout 1800 $PY sos_test.py signedN $d; done; done
done
