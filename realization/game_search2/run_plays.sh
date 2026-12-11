#!/bin/bash
# extract the plays of the finish ends (orders 20-32), one after the other; methods copied to methods/
for x in "s20_47_a 20" "s21_52_a 21" "s22_56_a 22" "erk23_60_a 23" "erk24_65_a 24" "erk25_71_a 25" "erk26_76_a 26" "erk27_83_a 27" "erk28_88_a 28" "erk29_94_a 29" "erk30_100_a 30" "erk31_107_a 31" "erk32_118_a 32"; do
  set -- $x
  venv/bin/python play.py methods/$1.txt $2 - 100 res2/play$2.json > logs/play$2.log 2>&1
done
