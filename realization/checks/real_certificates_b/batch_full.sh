#!/bin/bash
cd ~/rk_chk_real_b
python3 test_full.py methods/s25_p14_realization_small.txt 14 > logs/full_s25_p14.log 2>&1
python3 test_full.py methods/s20_p14_smaller.txt 14 110 > logs/full_s20_p14.log 2>&1
python3 test_full.py methods/s26_p16_small.txt 16 > logs/full_s26_p16.log 2>&1
python3 test_full.py methods/s29_p17_first.txt 17 > logs/full_s29_p17.log 2>&1
for f in lin16_s25_4 lin16_s25_2; do python3 test_full.py methods/$f.txt 16 --lin > logs/lin_$f.log 2>&1; done
for f in lin17_s28_a lin17_s28_b; do python3 test_full.py methods/$f.txt 17 --lin > logs/lin_$f.log 2>&1; done
for f in methods/fam16_*.txt; do g=$(basename $f .txt); python3 test_full.py $f 16 --lin > logs/lin_$g.log 2>&1; done
echo all done
