#!/bin/bash
# chain43.sh TAG SEED SECONDS ROUNDS : live zeros (zr) from all visible zeros found so far, then pipe43.sh, on one core
cat tmp/zv*.txt | awk 'NF==19' > in/v_$1.txt
timeout -k 10 $(($3+200)) julia tmp/zr.jl $2 $3 tmp/zr_$1.txt in/v_$1.txt pools/pool1.txt pools/pool2.txt pools/pool3.txt
bash tmp/pipe43.sh $1 $2 $4
