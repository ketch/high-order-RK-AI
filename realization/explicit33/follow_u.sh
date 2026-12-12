#!/bin/bash
# follow_u.sh: waits for zeros of the search A33u (second part for the tight first part k16T2), stops its four processes
# (process groups recorded in ../pids.txt at launch), then builds and tests the 122-stage method from zero 1 on this core.
cd ~/rk_explicit33/w
for i in $(seq 1 600); do [ -s data/A33u.zeros.jsonl ] && break; sleep 30; done
[ -s data/A33u.zeros.jsonl ] || { echo "no zero after 5 hours"; kill -TERM -1535601 -1535604 -1535607 -1535610; exit 1; }
sleep 240; kill -TERM -1535601 -1535604 -1535607 -1535610; sleep 10; kill -KILL -1535601 -1535604 -1535607 -1535610 2>/dev/null
cp data/A33u.zeros.jsonl data/A33u.zeros_final.jsonl; wc -l data/A33u.zeros_final.jsonl; date
./postR.sh A33u 1 data/k16T2.json data/s39_p18_realization_first.txt 122 33; date
python3 -B tools/forest_random.py tmp/erk33_122_A33u_1d.txt 122 34 23 150 > logs/forest23_u1d.log 2>&1
DPS=160 python3 -B tools/series_test_dps.py tmp/erk33_122_A33u_1d.txt 122 34 > logs/series160_u1d.log 2>&1; date; echo done
