#!/bin/bash
# sos_batch.sh: the Idea B tests of NOTES Section 4
cd ~/rk_realcert; PY=venv/bin/python
for c in quad1 quad2 quad3 quad4; do $PY sos_test.py $c 1; done
$PY realroots.py signed2; $PY sos_test.py signed2 1; $PY sos_test.py signed2 2
for W in "2,-2,1" "3,-3,1" "1,-1,1" "2,-1,-1,1" "3,-3,2,-1"; do
  echo "=== WEIGHTS=$W"; WEIGHTS=$W $PY realroots.py signedN
  for d in 1 2 3; do WEIGHTS=$W timeout 1200 $PY sos_test.py signedN $d; done
done
