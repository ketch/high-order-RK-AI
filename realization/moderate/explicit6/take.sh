#!/bin/bash
# take.sh TAG ORDER STAGES NAME: copies methods/erk<ORDER>_<STAGES>_<TAG>.txt and its data from the workstation (WS = ssh address, set by the caller) to methods/NAME.txt and runs both tests (seed 7, 110 digits)
cd "$(dirname "$0")"; t=$1 p=$2 n=$3 m=$4; [ -e methods/$m.txt ] && { echo "methods/$m.txt exists"; exit 1; }
scp -q "$WS:rk_explicit6/methods/erk${p}_${n}_$t.txt" methods/$m.txt || exit; scp -q "$WS:rk_explicit6/data/$t.jsonl" "$WS:rk_explicit6/data/$t.json" data/; cd ../../..; E=realization/moderate/explicit6
python3 realization/checks/tools/series_test_own.py $E/methods/$m.txt $n $p > $E/logs/series_$m.log 2>&1; python3 realization/checks/tools/forest_random.py $E/methods/$m.txt $n $p 7 110 > $E/logs/forest_$m.log 2>&1; python3 $E/summ6.py $m
