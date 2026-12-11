#!/bin/bash
# batch2.sh: defects.py (version with rank_on) on all stored tableaux and on the family tableaux built so far
cd ~/rk_realcert
for f in lin16_s25_4 lin16_s25_2 s26_p16_small s20_p14_smaller s25_p14_small s19_p12_small; do
  P=16; case $f in s20*|s25*) P=14;; s19*) P=12;; esac
  python3 defects.py methods/$f.txt $P > logs/def_$f.log 2>&1; done
for f in lin17_s28_a lin17_s28_b s29_p17_first; do python3 defects.py methods/$f.txt 17 > logs/def_$f.log 2>&1; done
