#!/bin/bash
# take8.sh NAME STAGES ORDER: both tests for methods/NAME.txt (seed 7, 110 digits), from the root of the repository; logs/{series,forest}_NAME.log
cd "$(dirname "$0")/../../.." || exit; E=realization/moderate/explicit8; m=$1 n=$2 p=$3
for t in series forest; do [ -e $E/logs/${t}_$m.log ] && { echo "logs/${t}_$m.log exists"; exit 1; }; done
python3 realization/checks/tools/series_test_own.py $E/methods/$m.txt $n $p > $E/logs/series_$m.log 2>&1
python3 realization/checks/tools/forest_random.py $E/methods/$m.txt $n $p 7 110 > $E/logs/forest_$m.log 2>&1
python3 $E/summ6.py $m
