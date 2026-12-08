#!/bin/bash
# test_both.sh NAME STAGES ORDER: both tests of methods/NAME.txt, output in logs/ (must not exist)
cd "$(dirname "$0")"; n=$1
python3 -B ../../checks/tools/series_test_own.py methods/$n.txt $2 $3 > logs/series_$n.log 2>&1; python3 -B ../../checks/tools/forest_random.py methods/$n.txt $2 $3 > logs/forest_$n.log 2>&1
tail -n 4 logs/series_$n.log | cut -c1-400; tail -n 3 logs/forest_$n.log | cut -c1-600
