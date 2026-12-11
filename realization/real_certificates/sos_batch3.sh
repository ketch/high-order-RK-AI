#!/bin/bash
# sos_batch3.sh: third round for the 4-node case (centered nodes, finer rounding)
cd ~/rk_realcert; PY=venv/bin/python
for W in "2,-1,-1,1" "3,-3,2,-1"; do for C in 0 1; do for DEN in 1000000 1000000000; do for d in 2 3; do
  echo "=== WEIGHTS=$W CENTER=$C DEN=$DEN d=$d"; WEIGHTS=$W CENTER=$C DEN=$DEN TRACE=1000 timeout 1800 $PY sos_test.py signedN $d
done; done; done; done
