#!/bin/bash
# batch3.sh: final version of defects.py on the stored tableaux (batch2.sh) and on every family tableau present
cd ~/rk_realcert
./batch2.sh
for f in methods/fam16_*.txt; do g=$(basename $f .txt); python3 defects.py $f 16 > logs/def_$g.log 2>&1; done
