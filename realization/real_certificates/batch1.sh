#!/bin/bash
# batch1.sh A|B: the runs of NOTES Section 2 (A: linear tableaux, B: controls)
cd ~/rk_realcert
if [ "$1" = A ]; then
  for f in lin16_s25_4 lin16_s25_2; do python3 defects.py methods/$f.txt 16 > logs/def_$f.log 2>&1; done
  for f in lin17_s28_a lin17_s28_b; do python3 defects.py methods/$f.txt 17 > logs/def_$f.log 2>&1; done
else
  python3 defects.py methods/s19_p12_realization_small.txt 12 > logs/def_s19_p12_small.log 2>&1
  python3 defects.py methods/s20_p14_smaller.txt 14 > logs/def_s20_p14_smaller.log 2>&1
  python3 defects.py methods/s25_p14_realization_small.txt 14 > logs/def_s25_p14_small.log 2>&1
  python3 defects.py methods/s26_p16_small.txt 16 > logs/def_s26_p16_small.log 2>&1
  python3 defects.py methods/s29_p17_first.txt 17 > logs/def_s29_p17_first.log 2>&1
fi
